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
- Refusals: the FP32 build refuses every configuration the single references do not verify, each with an
  err_fp32_* test (tests/fp32.cmake):
  - check_dycore_supported (atm_dycore.cpp): a scheme other than 'suite' with mesoscale_reference (except the
    verified single changes, fp32_single_change: cu_kain_fritsch, cu_tiedtke, sf_noahmp, sf_monin_obukhov,
    cld_fraction_thompson, mp_thompson_aerosols, bl_ugwp_gwdo, cam_lw / cam_sw, bl_mynn (RGMYNN), the convection /
    GWDO / cloud fraction 'off') or convection_permitting (except its verified single changes: cu_kain_fritsch,
    cu_tiedtke, cu_ntiedtke, sf_noahmp, cld_fraction_thompson, mp_thompson_aerosols, cam_lw / cam_sw, bl_ysu with
    sf_monin_obukhov_rev or sf_monin_obukhov (RGCPYSU, RGCPYSO), the convection / GWDO / cloud fraction 'off'): the
    longwave radiation, the microphysics or the land surface 'off' (RGXLW .. RGCPXLSM, FP64 references only) is
    refused with either suite (err_fp32_physics_scheme, err_fp32_physics_suite); config_radt_cld_overlap, config_microphysics_top, config_n_microp, config_greeness_update
    (config_radt_cld_dcorrlen is refused there too but never reaches it alone; config_oml1d, config_urban_physics and
    the LES models are verified by RGOML, RGURB, SCLES and SCTKE); a variable-resolution mesh (meshDensity other than 1)
    without mesoscale_reference or with lateral boundaries (RGV48 / RGV48L run mesoscale_reference on x5.30210); a
    physics suite on a mesh whose owned cells per rank (nCellsSolve; nCells on one rank) % 4 is not a tail a reference
    runs with that rank count and lateral-boundary setting, or fewer than 18, or whose nVertLevels is not 55 (the
    physics' 4-lane loops over a rank's owned cells are vectorised for n >= 4 with a tail of n % 4 scalar cells; the
    references run: one rank 2 (RG, RGCP, RGDEF, RGDT, RGV48) and 1 with the lateral boundaries (RGL, RGCPL); 2 ranks
    1 (RGP2, RG24P2, RGR24P2); 4 ranks 1 and 0 (the x1.10242 4-rank runs) and 2 and 1 with the lateral boundaries
    (RGLP4, RGLRP4); atm_dycore.hpp fp32_suite_owned_cells_verified, unit_fp32_owned_cells, fp32_mpi_err_tail3,
    fp32_mpi_err_tail2); Kessler on a mesh other than SC's owned cells % 4 = 0 with 40 levels (SC, SCP2, SCP4;
    fp32_kessler_mesh_verified, err_fp32_kessler_levels, fp32_mpi_err_kessler_tail); config_h_ScaleWithMesh with meshDensity other than 1 in the third scalar
    tail cell of meshScalingRegionalCell (nCells % 4 = 3) or with nCells < 4 (mesh_scaling_tail_unverified); on a
    spherical mesh a cell with nEdgesOnCell below 4 or above 7 (atm_initialize_deformation_weights' scalar loop and its
    second to sixth groups of cosf / sinf lanes, which no reference runs: x5.30210's heptagons run the first group and
    the three sincosf; err_fp32_nedges_3, err_fp32_nedges_8).
  - the fine-grid tests of check_physics_on_mesh (New Tiedtke's 15 km, the surface layers' 5 km, MYNN's 12 km) take
    the drivers' own float dx_p, the smaller of the scalar powf and the 4-lane powf (tools/cppmpas.cpp run): the
    double pow rounded to float can be one float above 15 km where a vector lane gives one below
    (err_fp32_min_dx_lane).
  - check_physics_supported (mpas_atmphys_control.cpp): the physics options off RG's value that no option set
    verifies (the soundings, the ozone climatology off; config_frac_seaice and config_do_DAcycling are refused by the
    namelist table first: the SST / skin / deep-soil updates (RGSST), config_microp_re (RGRE), the buckets and the
    convection / PBL intervals (RGOV), the albedo options and config_ysu_pblmix (RGOFF) are verified) and every
    config_mynn_* value off MPAS's default that is not one whole option set of RGMYL .. RGMYT or RGMY2 (each set verified by its single reference; a set's value alone stays refused, as in the FP64 build).
  - (the lateral boundaries and the IAU are verified by RGL, RGLR and RGIAU: the run command's early refusals are
    gone)
  - several ranks: the FP64 build's N-rank checks (check_physics_supported_on_ranks, the 2 and 4 rank counts, the GPU
    build's narrower set) on top of the FP32 refusals above; see "Several ranks" below.
  The cases of the State section below are verified; the other physics code compiles in FP32 but is unverified.
- atm_compute_mesh_scaling's cell loop: _ZGVbN4vv_powf for cells 1 .. 4*(nCells/4), powf for the rest (nCells >= 4;
  all powf below); the pair rule it had before failed RGV48's single initdump in cell 30209. camrad's lnpint / lnpmid
  loops: four columns per two _ZGVbN2v_log, log for the last ncol % 4 (the r8 routines keep the pairs); the pair
  rule there changes no binary32 output of RGCAM or of fp32_cam_column (ncol 2, 3, 6, 7, 11, 402, 403): no test
  distinguishes it. A double
  input variable is read and rounded to float (no reference has one; netCDF's NC_ERANGE for a value beyond the float
  range is an error where MPAS gives Inf).
- Mixed kinds as declared in the convection_permitting schemes: Thompson (mp_thompson.hpp `RK` for MT's REAL, double
  for its DOUBLE PRECISION process rates, slopes and size bins and the R8SIZE tables; every untyped literal `RK(..)`,
  the d0 literals double, x**y and MIN / MAX of two kinds in the wider kind as gfortran converts them; GAMMLN's
  double result rounded to REAL before WGAMMA's expf), MYNN's kind_phys8 locals of mym_turbulence and the DOUBLE
  PRECISION ones of mym_condensation, SQRT in its argument's kind (msqrt: a double sqrt of a float would carry the
  rest of the expression into double). Constants gfortran folds in binary32 are read from the single executable
  (MYNN's (b1*pmz)**(2/3), phh*b2/(b1*pmz)**(1/3), exp(-1.); Grell-Freitas' satvap logs).
- RRTMG: MPAS single reads RRTMG_LW_DATA / RRTMG_SW_DATA and reduces them in single precision; the FP32 build reads
  CPPWRF's real*4 images (rrtmg_*_tables_r4.bin, CPPWRF 48a5292e) from the --rrtmg directory.
- Mixed precision as declared: the WSM6 reflectivity (refl10cm_wsm6, mp_radar.F90) keeps its double precision
  locals and its real(kind_phys) ones; default REAL literals inside double expressions are single (mp_radar's
  lamda_radar = 0.10, (1./3.), m_complex_water_ray / m_complex_ice_maetzler, folded by gfortran: radar_init's
  stored constants are read from the single executable).

## FP32 on CUDA

`cppmpas_fp32_gpu` is the CUDA build of the same sources with real = float: the same kernels, launches and order as
`cppmpas_gpu`, and the CUDA build's arithmetic flags (`--fmad=false --ftz=false --prec-div=true --prec-sqrt=true`, no
fast math), so every float addition, multiplication, division and square root is the CPU FP32 build's IEEE operation.
The device computes MPAS's float libm calls with the CPU FP32 build's functions: core/libm.hpp's float overloads call
glibc 2.41's float ports (core/glibc_mathf.hpp: expf, logf, powf, sinf, cosf as libm's FMA variants with their fused
multiply-adds as fma(), the CORE-MATH functions) and one lane of libmvec's 4-lane float functions (core/libmvec_f4.hpp,
Intel's rcpps in powf, the masked lanes through the scalar ports), with the same lane rule `libm::mvec_lane` (kLanes =
4). These headers are CPPWRF's, whose CUDA FP32 identity build proved them on the device against the host for every
float input of the one-argument functions and on sampled pairs for powf and atan2f (CPPWRF docs/FP32_IDENTITY.md). The float selections are core/minmax.hpp's integer-domain selections (ptxas 13 folds a float setp + selp into FMNMX).
The host code of
`cppmpas_fp32_gpu` defines the C library's float functions with the same ports (core/glibc_mathf_host.cpp), as
`cppmpas_fp32` does.

Checks (tests/fp32.cmake, label gpu): `gpu_libm_fp32` (every float wrapper and the lane rule on the device against the
host: special values, 2^22 float bit patterns, pairs for powf / atan2f), `gpu_no_fp_minmax_fp32` (no min / max
instruction in the FP32 device code) and `gpu_no_approx_fp32` (no approximate PTX instruction, so no CUDA math
function), `gpu_cmp32_fp32` (the float comparisons on the device against the host, `7d0d6e4`), and MW, JW and SC on the GPU as on the CPU: `gpu_dycore_fp32_<case>_mpas_compare` / `_vs_cpu` (ten steps
against mpas842-sgl-* and against the CPU FP32 run), `gpu_initdump_fp32_<case>_all` / `_vs_cpu`, and (label long) the
forecasts' history and restart files and the restart runs (`gpu_dycore_fp32_*_all`).
The real-data cases (RG, RGR, RG24, RGCP, RGCP24, RGCPR, the single changes and option sets of both suites, the
limited area, the MYNN sets and the LES models: every case of the `fp32_` tests) have a GPU twin of every CPU FP32 test, `gpu_<name>` (tests/fp32.cmake
`fp32_add_test` / `fp32_set_props`: the same command with `cppmpas_fp32_gpu`, outputs under `gpu_fp32_*`), and their
steps and init blocks are compared with the CPU FP32 run's (`gpu_fp32_dycore_<case>_vs_cpu`,
`gpu_fp32_initdump_<case>_vs_cpu`). The physics needed no device change: the schemes are the CPU FP32 build's kernels,
their lane rules take MPAS's chunk (`its`, `ite`) on both sides, and a launch split by the column budget changes only
the storage.

## Several ranks

`cppmpas_fp32_mpi` (CMake `CPPMPAS_FP32` with `CPPMPAS_MPI`) is `cppmpas_fp32` on MPI_COMM_WORLD, and
`cppmpas_fp32_mpi_gpu` (with the CUDA backend) `cppmpas_fp32_gpu`'s. The decomposition, the halo exchanges, the gather
to the writing rank and the reductions are the FP64 build's (tests/mpi.cmake): the halo messages carry each float
widened to double and back (exact), and the reductions MPAS single makes on the run's path (the Thompson aerosols'
mpas_dmpar_min_real / max_real, physics_compatibility_check's max_real, CAM's and the LBC mask's max_int) are minima
and maxima, exact in either precision; no floating-point mpas_dmpar_sum_real is on the path. What depends on the rank
count in MPAS single, read from the reference executable (the per-line maps of the `-g` single build, checked against
the source): the physics' vectorised loops over a rank's owned cells (its..ite = cellSolveThreadStart..End,
mpas_atmphys_driver.F:272-273): the four-lane calls take the cells 1 .. 4*(n/4) of that rank and its last n % 4 cells
the scalar functions (mpas_to_physics' top-of-model pressure, mpas_atmphys_interface.F:496-505; camrad's lnpint / lnpmid
and coszrs over ncol; the 2-lane r8 loops of CAM over ncol). The port's lane rules already take `i - its` and the
chunk's length, so they follow each rank's count. meshScalingRegionalCell runs over the block's nCells (owned and
halo, mpas_atm_core.F:1176-1178) and is 1 on every uniform mesh; a variable-resolution mesh on several ranks stays
refused (check_mesh_density_on_ranks). The dynamics has no horizontal vectorised loop (time_integration's k loops are
innermost).

MPAS single's own N-rank runs (cppmpas-data PARALLEL_CASES with flavour single: rg_partition's sectors, NCAR's
graph.info.part.N for MW, JW, SC; the init and the lbc, iau, sfc and tables phases on one rank) differ from its
one-rank runs where a rank's tail changes a libmvec call: RGP4 from step 2 (qi; refcompare 48823095409), as MPAS FP64
does. Verified at tolerance 0 (tests/fp32_mpi.cmake, `fp32_mpi_*`): MW, JW, SC on 2 and 4 ranks (steps, forecast
restart and history fields; MW's restart run from the N-rank checkpoint), RG on 2 and 4 (steps, 2 h forecast), RG24
and RGR24 on 2 and 4 (24 h forecast, restart run from 12:10), RGCP on 4 (steps, forecast), and on 4 ranks RGCP24 /
RGCPR, RGL, RGLR, RGCAM, RGOML, RGIAU, RGKF, RGNMP, RGCFT, RGSFC, RGTDK, RGTHA, RGTHAG, RGRE, RGCPRE, RGCPRRE, RGSST,
RGCPSST, RGOV, RGOFF, RGCPOV, RGCPOFF (steps, forecast and restart run as their FP64 4-rank tests). The tails these runs
take: 1 (RGP2: 5121 cells per rank), 1, 1, 0, 0 (x1.10242 on 4 ranks), 2, 1, 1, 1 (RGL's 3621 cells). The GPU twins
(`gpu_fp32_mpi_*`: MW, JW, SC, RG, RG24, RGR24 on 2 and 4 ranks, RGCP on 4, and their steps against the CPU's) are
run on the GPU ([results](VERIFICATION.md#cuda-at-the-120-candidate)). Not on several ranks in FP32: what the FP64 build refuses
there, and the soundings (refused in FP32 on any rank count). Open on several ranks: the FP32 build has no copies of
the `mpi_gpu_err_*` tests (its refusals there are the FP64 build's code, tested in FP64) nor of
`mpi_physics_check_var2d`, `mpi_physics_cam_mxaerl` and `mpi_physics_thompson_aerosols` (the shared `par::Comm` code:
a float in a halo message is widened to double and back, exact for every value but a signalling NaN, which is
quieted); of the N-rank single references, RGP2, RGP4 and RGCPP4 have an Intel run identical to the AMD one
(refcompare), the others an AMD run.

## Order of cases and effort (estimates)

| Phase | Content | Effort | State at 1.1.0 (`058745a`) |
| --- | --- | --- | --- |
| 1 | this plan; references MW, JW, SC (AMD + Intel) and one RG single; build switch; MW, JW, SC on the CPU (steps, forecast, restart); CI cases | 3-5 days | Done |
| 2 | RG (mesoscale_reference): WSM6, New Tiedtke, YSU, GWDO, revised MM5 surface layer, Noah, RRTMG LW/SW, the MPAS physics interface and drivers in float; reuse CPPWRF's verified FP32 kernels where MPAS's code is WRF's; every vectorised physics loop's 4-lane rule | 1.5-2.5 weeks | Done |
| 3 | convection_permitting (Thompson with its double precision parts, Grell-Freitas, MYNN) and the single scheme changes (KF, Tiedtke, Noah-MP, CAM with its r8 parts, UGWP, OML, sounding, isobaric / convective diagnostics), restarts, IAU, LBCs, LES, multi-rank | 2-4 weeks | Done but the soundings and multi-rank (refused) |
| 4 | CUDA FP32 identity: the same kernels in float with --fmad=false, glibc's float ports and the 4-lane lanes on the device (CPPWRF has both), the float min / max selections; GPU proof of every FP32 case | 1-2 weeks plus GPU time | Done on `sm_75` (before the merge) and `sm_89` (409 / 409); on `sm_120` the instruction checks and the MYNN GPU tests (96 / 96) pass |

Bottlenecks: each vectorised loop's lane rule and guard must be read from the single executable (they are not the
double build's); physics init tables folded by gfortran in binary32 (CPPWRF's experience: Thompson, WSM6, MYNN
constants); the remaining compile-only physics paths. FP32 breadth equal to FP64's is not reachable by 2026-12-20 (estimate made before phase 1).

## State

**Done at 1.1.0 (`058745a`).**

| Done | Detail |
| --- | --- |
| CPU | Every case of tests/fp32.cmake passes at tolerance 0 in the full CPU workflow (runs 47775619863 and 47775638822): the cases below, the three column checks and the `err_fp32_*` refusals. |
| CUDA, `sm_89` | All 409 FP32 GPU tests on one NVIDIA L4; GPU mutants 100, 102, 103, 104 killed. |
| CUDA, `sm_75` | MW, JW, SC (39 GPU tests, `be287fd`) and with the real-data and LES cases of that commit (257 GPU tests, `3a8c0b2`) on a Tesla T4, before the merge. |
| CUDA, `sm_120` | All 409 FP32 GPU tests in a sandboxed container (`CPPMPAS_RRTMG_CHUNK=1024`); `gpu_no_fp_minmax_fp32`, `gpu_no_fp_minmax` and `gpu_cmp32_fp32` pass (0 float and 0 FP64 min / max instructions); GPU mutant 102 killed; all 96 MYNN GPU tests (44 FP32, 52 FP64) pass. |
| Device fixes | Float comparisons in the integer domain (`b3bf6a3`; ptxas folded float clamps into `FMNMX` on `sm_80` and later); FP32 CAM's `pin8` / `hybi8` in managed memory (`9b7ab59`). |

**Done since 1.1.0 (the 1.2.0 candidate).** Results and runs: [verification](VERIFICATION.md#120-candidate).

| Done | Detail |
| --- | --- |
| CPU | The full CPU workflow at `982757b7`: the 1.1.0 cases, RGV48 and RGV48L, the year-end cases RGYE, RGCPYE, RGCPNMPYE, RGCAMYE and RGSSTYE, and on 2 and 4 ranks the cases of [several ranks](#several-ranks). |
| CUDA, `sm_80` and `sm_120` | At `eeab4b21`, every FP32 GPU test, one rank and MPI with CUDA, on one A100 and on one RTX PRO 6000 Blackwell; GPU mutants 98-103 and 108-111 killed on the A100. The year-end cases' GPU tests: TODO(release). |

**Remaining at the 1.2.0 candidate.**

| Remaining | Detail |
| --- | --- |
| Variable resolution | mesoscale_reference on one rank (RGV48, RGV48L: x5.30210). Refused: other suites or none, lateral boundaries, several ranks. No restart-run reference (MPAS's restart run starts the physics alarms at the restart time, so the forecast is no reference for it). |
| Other mesh sizes with physics | Accepted per rank only for the owned-cell tails (nCellsSolve % 4) the references run with that rank count: 2 on one rank (1 with the lateral boundaries), 1 on 2 ranks, 0 or 1 on 4 ranks (1 or 2 with the lateral boundaries), at least 18 cells, 55 levels; Kessler only with tail 0 and 40 levels (SC's mesh). Everything else is refused. |
| Scheme-off cases | RGXLW .. RGCPXLSM have FP64 references only. |
| Options without a single reference | Refused: the soundings, the ozone climatology off, the cloud overlap, greenness, microphysics-top and `config_n_microp` options (RGOVL*, RGGRN, RGMPT, RGNMIC; so RGOVLELYE too), and the GOCART aerosols on one rank (RGTHAG, RGCPTHAG; verified on 4 ranks). Accepted with FP64 references only (as in FP64): RG120, RG120L, RGCP120, RGLY, RGXT. |
| Open libmvec sites | The sites marked "open" in the table below (BEP / BEM, `init_nazdir_`, `mpas_reconstruct_1d`, the UGWP init routines): no lane rule was read for them from the single executable. |

Verified on the CPU at tolerance 0 (tests/fp32.cmake): RG (mpas842-sgl-rg-002, mesoscale_reference: steps 0-10,
initdump, the 2 h forecast's every stream file), RGR (mpas842-sgl-rgr-001: the restart run from 01:10) and RG24
(mpas842-sgl-rg24-001: the 24 h forecast's every stream file), MW (mpas842-sgl-mw-001: steps 0-10, initdump, the 1 h
forecast's history and restart files, the restart run), JW (mpas842-sgl-jw-002: steps, initdump, 24 h forecast)
and SC with Kessler (mpas842-sgl-sc-002: steps, initdump, 30 min forecast, restart run). The single changes of
mesoscale_reference on RG's mesh with MPAS's generated namelist and streams (steps 0-10, the 24 h forecast's every
stream file, the restart run from 12:00 to 24:00): RGKF (Kain-Fritsch, mpas842-sgl-rgkf-002), RGTDK (the original
Tiedtke, mpas842-sgl-rgtdk-002), RGNMP (Noah-MP, mpas842-sgl-rgnmp-002), RGCFT (Thompson's cloud fraction,
mpas842-sgl-rgcft-002) and RGSFC (the original MM5 surface layer, mpas842-sgl-rgsfc-002); the option sets on the
same package: RGRE (config_microp_re, mpas842-sgl-rgre-002), RGOV (the buckets, the convection / PBL / radiation
intervals, mpas842-sgl-rgov-002), RGOFF (the convection, GWDO and cloud fraction 'off', the albedo options off,
config_ysu_pblmix, mpas842-sgl-rgoff-002) and RGSST (the SST / skin / deep-soil updates, 48 h with the surface
stream and the restart run from 24:00, mpas842-sgl-rgsst-002; physics_update_sstskin's folded constants are the single
executable's, checked by static_assert); RGDT (x1.40962, config_dt = 480 s from 09 UTC, 6 h, mpas842-sgl-rgdt-002); Noah-MP's option sets RGNMC .. RGNMH
(mpas842-sgl-rgnmcd-002, rgnmef-002, rgnmgh-002); RGDEF (MPAS's default configuration on x1.40962, 24 h,
mpas842-sgl-rgdef-002); the limited-area mesh with the lateral boundaries, RGL (steps, 24 h forecast,
mpas842-sgl-rgl-002) and RGLR (the forecast and the restart run from 09:00, mpas842-sgl-rglr-002); Noah-MP's RGNMA and
RGNMB (mpas842-sgl-rgnmab-002); RGTHA (Thompson with the aerosols on the single-change package, mpas842-sgl-rgtha-002:
the aerosol profile's 4-lane expf of init_thompson_aerosols_formpas and the RRTMG shortwave aerosol optics of aer_opt 3
in REAL, their DATA tables and literals binary32); RGIAU (the IAU, mpas842-sgl-rgiau-002, whose increments the single
recipe writes in single precision: cppmpas-data 62eec37); the NOAA-GSL UGWP drag, RGUGWP (the orographic drag,
mpas842-sgl-rgugwp-002) and RGNGW (with the non-stationary drag and its diagnostics, mpas842-sgl-rgngw-002: kind_phys is
RKIND, so the NGW's state and arithmetic are binary32; its exp / sin loops 4-lane); RGOML (the 1-d ocean mixed layer,
mpas842-sgl-rgoml-002); the LES models SCLES and SCTKE (mpas842-sgl-scles-002, sctke-002); RGURB (Noah-MP with the
urban physics on x1.40962, mpas842-sgl-rgurb-002); the CAM radiation, RGCAM (mpas842-sgl-rgcam-002) and with
convection_permitting RGCPCAM (rgcpcam-002); the single changes of convection_permitting on RGCP24's package, RGCPKF,
RGCPTDK (rgcpkftdk-002), RGCPNTK, RGCPNMP (rgcpntknmp-002), RGCPCFT, RGCPTHA (rgcpcfttha-002), and its option sets
RGCPOV, RGCPOFF (rgcpovoff-002), RGCPSST (rgcpsst-002), RGCPRE / RGCPRRE (rgcpre-002), the limited area RGCPL /
RGCPLR (rgcpl-002); the MYNN option sets RGMYL, RGMYP (rgmylp-002), RGMYM, RGMYB (rgmymb-002), RGMYC (rgmycd-002),
RGMYT (rgmyt2-002), each set whole; RGMY2 (closure 2.0, rgmyt2-002); the PBL / surface-layer pairs RGCPYSU and
RGCPYSO (convection_permitting with YSU and the revised or the original MM5 surface layer, rgcpys-002) and RGMYNN
(mesoscale_reference with MYNN, rgmynn-002), identical on their first run (CI 47609780799; no numeric change). At 1.1.0, for 33 of the 48 single
releases an AMD and an Intel run were identical (refcompare, [REFERENCES](REFERENCES.md)) and the other 15 recorded no such run; the counts of the 1.2.0 candidate are under [FP32 verification](VERIFICATION.md#fp32). mpas842-sgl-rg-001 / -002 (RG, mesoscale_reference) exist for phase 2. Lane rules read
from the single executable so far: atm_recover_large_step_variables, atm_init_coupled_diagnostics,
atm_initialize_deformation_weights (sphere path), Kessler's sedimentation and production loops (n >= 4); the
reference_u Coriolis term of atm_compute_dyn_tend_work (the double rule: second j of a pair 4-lane cosf / sinf for
k <= 4*(nVertLevels/4) when nVertLevels >= 4); the physics: sf_sfclayrev_run loops 5 and 30 and the
sf_sfclayrev_init table loop (250 iterations of 4 lanes), refl10cm_wsm6's log10 (two 2-lane calls per four levels),
radar_init's wgamma (12 _ZGVbN2v_log, 3 _ZGVbN4v_expf), the isobaric / convective diagnostics' loops; the other
4-lane physics sites (mpas_to_physics, driver_convection, driver_cloudiness, cu_ntiedtke_run, mp_wsm6_run) take the
same libm::mvec_lane rule and are proven by RG's steps and forecast. RGCP (mpas842-sgl-rgcp-002,
convection_permitting: Thompson, Grell-Freitas, MYNN PBL and surface layer, Noah, RRTMG, cloud fraction): steps
0-10, initdump and the 2 h forecast's every stream file; its lane rules: MYNN's dissipative heating loop (4-lane powf /
expf for k - kts < 4*(n/4), n >= 4), DMP_mf's plume-width loops (the first one vectorised too in single precision:
two _ZGVbN4vv_powf whose results both loops use), sf_mynn_run's two pows (sfclayrev's vm::pow), sf_mynn_init (the
sf_sfclayrev_init loop); Thompson's mp_thompson calls no libmvec function in single precision (the double build's
2-lane rain-slope and fall-speed pows are scalar there), and calc_refl10cm's dBZ loop takes two _ZGVbN2v_log10 per
four levels (libm::mvec_lane in double; the vector and the scalar log10 agree on every value the references and the
column checks reach, so no test tells this rule from another). RGCPR (mpas842-sgl-rgcpr-001): RGCP's 24 h forecast
and its restart run from 12:10 to 24:00 (label long). The Thompson and MYNN column checks (tests/thompson_column, mynn_column)
run in FP32 against MPAS's own code built with MPAS single's flags (fp32_thompson_column, fp32_mynn_column).
The single changes: kf_eta_para's ES loop and
its EXN loops (4 lanes from the first level, KF_LUTAB scalar), tiecnv's conversion loop (4-lane vectors of columns),
sfclayinit (250 iterations of 4 lanes) and sfclay1d's loops 5 and 30, Noah-MP's soilwatermain exp and the MOST
routines' four logarithms in one 4-lane call; MM5's sfclayinit folds 2.*ATAN(1.) in binary32 (atanf(1.f), correctly
rounded). Shared kernels in float: the KF tables (KF_LUTAB) are instantiated for float as CPPWRF's; Noah-MP's TOPMODEL
groundwater (GroundWaterTopModelMod.F90:131) keeps its real(kind=8) power in double.

## CAM radiation in MPAS single (RGCAM, RGCPCAM; fp32_cam_column)

CAM is r8 in MPAS single, but its literals without `_r8` are default REAL constants (binary32, widened where an r8
takes them): in the port every such literal is `real(...)` and the `_r8` / `d0` ones that are inexact in binary32 or
meet an integer stay double (radclwmx's `cldmin = 1.0d-80`, radcswmx's `0.999999_r8`, `0.85_r8`, `0.725_r8`, `0.7_r8`,
`0.001_r8`, param_cldoptics_calc's `0.01_r8`, `1.e-10_r8`, `1.0_r8/nrh`); a REAL expression of literals folds in
binary32 (`1./250.`); gffgch's `log10(ps)` is the fold of log10 of binary32 1013.246 (the single .rodata). REAL
variables: camrad's XT24, TLOCTM, HRANG, XXLAT and coszrs (4-lane `_ZGVbN4v_sinf` / `_ZGVbN4v_cosf` for the first
4*(n/4) columns, `sincosf` / `cosf` for the rest), q, landfrac, snowh, TSK**4 of lwups; radini's dummies (gravit =
100.*gravx in REAL); aerosol_init's `1.e-7*(1.-hybi)`; the persistent abstot_3d / absnxt_3d / emstot_3d (what later
calls read is the r8 value rounded to binary32). r8: oznint (`JULIAN + 1.0_r8`, getfactors). The DATA wavmin / wavmax
are REAL, so `wavmin(ns) == 0.700_r8` (and 0.701, 0.702) never holds and radcswmx's intervals 10-16 keep interval 9's
indxsl = 1. The r8 loops keep the double build's 2-lane rules (column check with 16 and 17 columns).

## libmvec call sites of the single executable (all schemes)

`nm -D` of the mpas-8.4.2-single executables: atmosphere_model imports the 4-lane `_ZGVbN4v_{atanf,cosf,expf,logf,
sinf}` and `_ZGVbN4vv_powf` and, from its double precision parts, `_ZGVbN2v_{cos,exp,log,log10}` and `_ZGVbN2vv_pow`;
init_atmosphere_model `_ZGVbN4v_{cosf,expf,sinf}`, `_ZGVbN4vv_powf`, `_ZGVbN2v_acos`, `_ZGVbN2v_sin`; build_tables
`_ZGVbN4v_expf` and the 2-lane exp / log / log10 / pow. Every 4-lane float function is in core/libmvec_f4.hpp (CPPWRF
492d33c9, commit c55e46d), so the float libm / libmvec is complete; what remains per scheme is each site's lane rule
and guard. The call sites of atmosphere_model per routine (objdump -d, call counts; a routine's sites include the
unrolled copies), and what verifies each:

| Routine | libmvec calls (call sites) | Verified by |
| --- | --- | --- |
| atm_core::atm_compute_mesh_scaling | N4vv_powf x1 | RGV48 (fp32_initdump_RGV48_all: 4-lane cells 1-30208, powf 30209-30210) |
| atm_core::atm_initialize_deformation_weights | N4v_cosf x6, N4v_sinf x6 | JW (`3c8c31e`) |
| atm_time_integration::atm_compute_dyn_tend_work | N4v_cosf x1, N4v_sinf x1 | rule read (`997dffc`), term +-0 in all cases |
| atm_time_integration::atm_init_coupled_diagnostics | N4vv_powf x2 | MW (`c55e46d`) |
| atm_time_integration::atm_recover_large_step_variables_work | N4vv_powf x1 | MW (`c55e46d`) |
| bl_mynn::bl_mynn_run | N4v_expf x1, N4vv_powf x1 | RGCP (dissipative heating, n >= 4) |
| bl_mynn_subroutines::dmp_mf | N4vv_powf x2 | RGCP (the first plume loop's l**d, used by both loops) |
| bl_mynn_subroutines::mym_turbulence | N4v_expf x1 | refused (spp_pbl branch) |
| bl_mynn_subroutines::topdown_cloudrad | N4vv_powf x1 | no rule needed: the pow feeds only KHtopdown, which bl_mynn_run discards (bl_mynn.hpp:2450); the top-down TKE source runs in the MYNN sets |
| cires_ugwpv1_module::cires_ugwpv1_init | N4v_expf x1 | RGNGW |
| cires_ugwpv1_solv2::cires_ugwpv1_ngw_solv2 | N4v_expf x2, N4v_sinf x1 | RGNGW |
| cu_ntiedtke::cu_ntiedtke_run | N4v_expf x4 | RG |
| init_nazdir_ | N4v_cosf x1, N4v_sinf x1 | open |
| module_cu_kfeta::kf_eta_para | N4v_expf x1, N4vv_powf x3 | RGKF |
| module_cu_tiedtke::tiecnv | N4v_expf x1 | RGTDK |
| module_mp_kessler::kessler | N4v_expf x1, N4vv_powf x6 | SC (`2567328`) |
| module_mp_thompson::calc_refl10cm | N2v_log10 x2 | rule read (two calls per four levels); no test distinguishes it |
| module_mp_thompson::freezeh2o | N2vv_pow x2 | build_tables only (the tables are the reference's files) |
| module_mp_thompson::qr_acr_qg | N2v_exp x2, N2vv_pow x2 | build_tables only (the tables are the reference's files) |
| module_mp_thompson::qr_acr_qs | N2v_exp x4, N2vv_pow x2 | build_tables only (the tables are the reference's files) |
| module_mp_thompson::table_dropevap | N2vv_pow x1 | fp32_thompson_column (thompson_init dump) |
| module_mp_thompson::thompson_init | N2v_exp x10 | fp32_thompson_column (thompson_init dump) |
| module_ra_cam::aer_trn | N2v_exp x1 | not reached: MPAS calls it only with `strat_volcanic`, which is `.false.` and never set (module_ra_cam.F:1352, module_ra_cam_support.F:355) |
| module_ra_cam::camrad | N2v_log x8, N4v_cosf x2, N4v_sinf x1 | RGCAM, fp32_cam_column (coszrs in REAL: 4 lanes for 4*(n/4) columns, sincosf / cosf for the rest; lnpint / lnpmid of REAL pressures: 4 columns per two N2v_log, log for the rest, rule read, no test distinguishes it) |
| module_ra_cam::radabs | N2v_exp x10, N2v_log x8, N2vv_pow x2 | RGCAM, fp32_cam_column |
| module_ra_cam::radems | N2v_exp x9, N2v_log x4, N2vv_pow x1 | RGCAM, fp32_cam_column |
| module_ra_cam_support::cldclw | N2v_exp x1, N2v_log x1 | RGCAM, fp32_cam_column |
| module_ra_cam_support::cldems | N2v_exp x1 | RGCAM, fp32_cam_column |
| module_ra_cam_support::trcabn | N2v_exp x3 | RGCAM, fp32_cam_column |
| module_ra_cam_support::trcab | N2v_exp x3 | RGCAM, fp32_cam_column |
| module_ra_cam_support::trcems | N2v_exp x3 | RGCAM, fp32_cam_column |
| module_ra_cam_support::trcmix | N2v_cos x2 | RGCAM, fp32_cam_column |
| module_ra_cam_support::trcplk | N2v_exp x9, N2vv_pow x2 | RGCAM, fp32_cam_column |
| module_ra_cam_support::trcpth | N2v_exp x10, N2vv_pow x2 | RGCAM, fp32_cam_column |
| module_ra_rrtmg_sw_aerosols::calc_aerosol_rrtmg_sw | N4v_expf x2, N4v_logf x16 | RGTHA (the expf of the RH loop; the logf are the Angstrom options MPAS does not run) |
| module_sf_bep_bem::albwindow | N4v_sinf x2, N4vv_powf x4 | open |
| module_sf_bep_bem::bep1d | N4vv_powf x16 | open |
| module_sf_bep_bem::bep_bem | N4vv_powf x16 | open |
| module_sf_bep_bem::upward_rad | N4vv_powf x5 | open |
| module_sf_bep::upward_rad | N4vv_powf x3 | open |
| module_sf_sfclay::sfclay1d | N4vv_powf x2 | RGSFC |
| module_sf_sfclay::sfclayinit | N4v_atanf x1, N4v_logf x3, N4vv_powf x1 | RGSFC |
| mpas_atmphys_driver_cloudiness::driver_cloudiness | N4vv_powf x1 | RG |
| mpas_atmphys_driver_convection::driver_convection | N4vv_powf x1 | RG |
| mpas_atmphys_init_microphysics::init_thompson_aerosols_formpas | N4v_expf x2 | RGTHA |
| mpas_atmphys_interface::mpas_to_physics | N4v_expf x1, N4v_logf x2 | RG |
| mpas_convective_diagnostics::convective_diagnostics_compute | N4v_expf x1, N4v_logf x1, N4vv_powf x1 | RG (diag stream) |
| mpas_geometry_utils::mpas_unit_test_wachspress_hexagon | N4v_cosf x1, N4v_sinf x1 | unit test only |
| mpas_isobaric_diagnostics::compute_slp | N4v_expf x1 | RG (diag stream) |
| mpas_isobaric_diagnostics::interp_diagnostics.constprop.0 | N4v_expf x3, N4v_logf x7 | RG (diag stream) |
| mpas_vector_reconstruction::mpas_reconstruct_1d | N4v_cosf x2, N4v_sinf x2 | open |
| mp_radar::radar_init | N2v_exp x48, N2v_log x12, N4v_expf x3 | RG |
| mp_wsm6::mp_wsm6_run | N4v_expf x4, N4v_logf x4 | RG |
| mp_wsm6::refl10cm_wsm6 | N2v_log10 x2 | RG |
| pedotransfersr2006mod::pedotransfersr2006 | N4v_logf x2, N4vv_powf x1 | RGNMA .. RGNMH (`soil` 3 with `pedo` 1); rule not read separately |
| resistanceabovecanopymostmod::resistanceabovecanopymost | N4v_logf x1 | RGNMP |
| resistancebaregroundmostmod::resistancebaregroundmost | N4v_logf x1 | RGNMP |
| sf_mynn::sf_mynn_init | N4v_atanf x3, N4v_logf x7, N4vv_powf x7 | RGCP |
| sf_mynn::sf_mynn_run | N4vv_powf x2 | RGCP |
| sf_sfclayrev::sf_sfclayrev_init | N4v_atanf x3, N4v_logf x7, N4vv_powf x7 | RG |
| sf_sfclayrev::sf_sfclayrev_run | N4vv_powf x2 | RG |
| snowthermalpropertymod::snowthermalproperty | N4vv_powf x1 | RGNMA .. RGNMH (the `pow` in `tksno` 5); rule not read separately |
| soilwatermainmod::soilwatermain | N4v_expf x1 | RGNMP |
| ugwp_conv_init::init_conv_gws | N4v_cosf x1, N4v_sinf x1 | open |
| ugwp_fjet_init::init_fjet_gws | N4v_cosf x1, N4v_sinf x1 | open |
| ugwp_okw_init::init_okw_gws | N4v_cosf x1, N4v_sinf x1 | open |
| ugwp_wmsdis_init::initsolv_wmsdis | N4v_cosf x1, N4v_expf x1, N4v_sinf x1 | RGNGW (cosf / sinf of nazd = 4 angles; the expf loops are overwritten) |

Double precision inside the single build (keep these double; the rest of a scheme is float): the MPAS sources with
`d0` literals, `R8KIND` / `kind_phys8`, `dble()` or `double precision` declarations are module_mp_thompson.F (123),
module_mp_radar.F / mp_radar.F90 (86), libmassv.F (36), module_bl_ugwp_gwdo.F (35), module_bl_gwdo.F (16),
module_cam_error_function.F (13), mpas_atmphys_driver_gwdo.F (11), mpas_atmphys_functions.F (8), module_ra_rrtmg_lw.F
(7), sf_mynn_pre.F (6), module_sf_mynn.F (4), module_ra_cam_support.F (3), mpas_convective_diagnostics.F (2),
module_ra_cam.F, mpas_atmphys_camrad_init.F (1 each). GWDO, RRTMG, the radar and the convective diagnostics are
verified by RG. Constants gfortran folds at compile time (a Fortran parameter expression, an intrinsic of constants,
e.g. mp_radar's m_complex_water_ray, mpas_atmphys_update_surface's sqrt(rho/rhow) and f1) are read from the single
executable's .rodata, never recomputed in another precision.
