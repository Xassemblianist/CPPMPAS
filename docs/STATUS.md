# Port status and verification cases

These cases document FP64 comparisons with MPAS-Atmosphere 8.4.2 at tolerance 0. The FP32 build and its cases are
described in the FP32 bullet below.
The reference uses gfortran 14.2 with `-O3 -fdefault-real-8 -fdefault-double-8` on glibc 2.41 and one rank
(the MPI cases: MPAS's own runs on as many ranks).
The real-data references use the Intel `libmvec` preload.

The preload is part of the reference. Unmodified MPAS itself gives different results on Intel and AMD CPUs, because
glibc's vector `log` uses `rcpps`, whose result differs between the two vendors. The RG references
`mpas842-dbl-rg-001` and `-002` (AMD) differ from `-003` (Intel). With the preload, Intel and AMD runs match
in the RG reference cross-check. See [docs/REFERENCES.md](REFERENCES.md).

- **RG24.** The 24 h real-data forecast on the x1.10242 mesh uses the full `mesoscale_reference` suite. Both
  builds match `mpas842-dbl-rg24-001` bit for bit across all 19 history, diagnostics and restart files and
  all 2168 variables. The comparison excludes only the value of the random `file_id` global attribute.
  It compares the attribute's presence, type and position, and it compares `parent_id`.
- **GPU.** At `058745a` (1.1.0), all 2,500 one-rank FP64 GPU tests passed on an NVIDIA A100-SXM4-40GB (`sm_80`), and the
  delayed-launch sweep passed 1,867 checks; the 1.2 GPU runs are in the
  [verification results](VERIFICATION.md#cuda-for-the-120-release). Test registration alone does not
  establish a GPU result. See [GPU coverage gaps](VERIFICATION.md#known-gaps) and the
  [RGCPTHAG cold-start check](VERIFICATION.md#refusals-added-in-12).
  `cppmpas_gpu` has no MPI: several ranks on the GPU run `cppmpas_mpi_gpu` (below).
  See [verification results](VERIFICATION.md).
  The dycore, physics schemes, radiation kernels and diagnostics kernels run on the device. Physics
  initialization, the greenness update, scalar solar setup (`radconst`), the isobaric level arrays,
  the `refl10cm_1km_max` reset, the clock and stream I/O (including LBC and surface updates) run on the host.
  See [tests/gpu_test.py](../tests/gpu_test.py).
- **Timing.** See the [historical FP64 measurements](VERIFICATION.md#speed) and [timing report](../tools/timing/README.md).
- **FP32 on one rank.** See [CPU comparisons by version](VERIFICATION.md#fp32) against MPAS
  `PRECISION=single`, including the [year-end evidence](VERIFICATION.md#the-year-end).
- **FP32 on several ranks (since 1.2).** See [cases and partitions](FP32_PLAN.md#several-ranks)
  and the [single-precision archives](REFERENCES.md#single-precision-references). The CUDA subset
  has [separate results](VERIFICATION.md#cuda-for-the-120-release).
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
  `convection_permitting` restart is verified with RGCP24's options. CTest also defines CUDA comparisons
  with the same reference and the CPU output.
- **RGKF (Kain-Fritsch).** RG's mesh with MPAS's generated default namelist and streams and
  `config_convection_scheme = 'cu_kain_fritsch'` (CPPWRF's Kain-Fritsch kernel with MPAS's parameters,
  `src/physics/cu_kf.hpp`). Against `mpas842-dbl-rgkf-001`: steps 0 through 10 (165 variables), the 24 h forecast
  (16 files, 2074 variables) and the restart run from the 12:00 checkpoint (9 files, 1131 variables).
- **RGNMP (Noah-MP).** The same set-up with `config_lsm_scheme = 'sf_noahmp'` as the only physics override and
  the 23 `config_noahmp_iopt_*` options at their Registry defaults. Both builds match `mpas842-dbl-rgnmp-001` at
  steps 0 through 10, in the 24 h forecast and in the restart run from the 12:00 checkpoint.
- **RGNMA ... RGNMH (Noah-MP options).** RGNMP's set-up with the other `config_noahmp_iopt_*` values that MPAS's
  code has, several per case where their code is independent (cppmpas-data `ci/rgnm/README.md`): every `dveg` 1-9,
  `crs` 2, `btr` 2-3, `runsrf` 1-7, `runsub` 1-4 and 6-8, `sfc` 2, `frz` 2, `inf` 2, `rad` 1-2, `alb` 2, `snf` 2-5,
  `tksno` 2-5, `tbot` 1, `stc` 2-3, `gla` 2, `rsf` 1-3 and `soil` 2-3 (the soil composition `soilcl1`-`soilcl4`,
  `soilcomp` and MPAS's `PedoTransferSR2006`). Each case has RGNMP's tests against `mpas842-dbl-rgnm{ab,cd,ef,gh}-001`:
  steps 0 through 10, the 24 h forecast and the restart run from 12:00. Refused: `runsrf` 8 and `infdv` /= 1 (the
  dynamic VIC runoff reads an unset local in MPAS), `runsub` 5 (MPAS never initialises the MMF groundwater), `pedo`
  /= 1, and `soil` 4, `crop`, `irr`, `irrm`, `tdrn` > 0, which MPAS itself stops on. Each case's set is accepted only
  whole, as its reference ran it: one of its values alone, a part of it or values of two cases are refused.
- **RGURB (urban physics).** `config_urban_physics = true` with Noah-MP (Registry defaults) on x1.40962 with MPAS's
  generated default namelist and streams (x1.10242 has no urban cell; x1.40962 has six). MPAS runs no urban canopy
  model: the option only makes Noah-MP give its urban cells NATURAL's vegetation tables and, on a cold start, a
  vegetated initial state (cppmpas-data `ci/rgurb/README.md`). Against `mpas842-dbl-rgurb-001`: steps 0 through 10,
  the 24 h forecast and the restart run from 12:00 on the CPU; CUDA checks defined. Refused: the option with Noah
  (which MPAS ignores), with non-default `config_noahmp_iopt_*` values, with `convection_permitting`, without a
  physics suite and on several ranks.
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
  run from 24:00. The `surface` stream reads `sst` and `xice` from one file every 6 h in RGSST.
  The interval need not be a multiple of the time step. With RGSSTYE's 595 s step, the stream reads on
  the first step at or after each scheduled time.
- **RGSU*, RGCPSU* (RGSST's surface updates one or two at a time).** Any one or two of the three updates, the others
  false, with either suite (RGSUS, RGSUD, RGSUT, RGSUSD, RGSUST, RGSUDT; RGCPSU*), each on RGSST's package. The CPU
  build matches `mpas842-dbl-rgsu{s,d,t,sd,st,dt}-001` and `rgcpsu*-001` at steps 0 through 10, in the 48 h forecast
  and in the restart run from 24:00 (FP32 against the `sgl` twins). Without `config_sst_update` the `surface`
  stream's `input_interval` is `none`. One rank only; the GPU twins passed on an A100.
- **RGOV (physics intervals and buckets).** The LW radiation, SW radiation, convection and PBL intervals are
  01:00:00, 00:20:00, 00:30:00 and 00:24:00, respectively. Bucket rollover uses 00:50:00, 2 mm for each rain bucket
  and 5e6 for the radiation bucket. Both builds match `mpas842-dbl-rgov-001` at steps 0 through 10, in the 24 h
  forecast and in the restart run from 12:00.
- **RGOFF (scheme and surface switches).** Convection, GWDO and cloud fraction are set to `off` (cloud fraction
  resolves to `cld_incidence` with radiation active), `config_sfc_albedo` and `config_sfc_snowalbedo` are false,
  and `config_ysu_pblmix` is true. Both builds match `mpas842-dbl-rgoff-001` at steps 0 through 10, in the 24 h
  forecast and in the restart run from 12:00.
- **RGCPSST, RGCPOV, RGCPOFF (the override sets with `convection_permitting`).** RGSST's surface updates, RGOV's
  intervals and buckets (Grell-Freitas runs when the convection alarm rings; Thompson's `rainnc` rolls over as WSM6's)
  and RGOFF's switches without `config_ysu_pblmix`, each with `config_physics_suite = 'convection_permitting'` on
  the same packages. The CPU build matches `mpas842-dbl-rgcpsst-001`, `rgcpov-001` and `rgcpoff-001` at steps 0
  through 10, in the forecast and in the restart run.
- **RGCD*, RGCPCD* (RGOV's cadences one part at a time).** RGOV's package with one part of its set at RGOV's values
  and the set's other options at their Registry defaults: the LW interval 01:00:00 (RGCDLW), both radiation
  intervals (RGCDRAD), `config_conv_interval` 00:30:00 (RGCDCU), `config_pbl_interval` 00:24:00 (RGCDPBL),
  `config_bucket_update` 00:50:00 with RGOV's bucket sizes (RGCDBS); RGCPCD* the same
  with `convection_permitting`. The CPU build matches `mpas842-dbl-rgcd{a,b,c,d}-001` and `rgcpcd{a,b,c,d}-001`
  (FP64) and the FP32 build `mpas842-sgl-rgcd{a,b,c,d}-001` and `rgcpcd{a,b,c,d}-001` at steps 0 through 10, in the
  24 h forecast and in the restart run from 12:00. Only these values on one rank, at `config_dt = 720` and on a
  quasi-uniform mesh, are accepted (other values of the set, two parts together, the parts on several ranks and
  RGOV's set or a part at another time step or on a variable-resolution mesh are refused; RGOV's whole set only at
  RGOV's values). The GPU twins passed on an A100. The
  SW interval alone (00:20:00 with LW 00:30:00) stays refused: MPAS 8.4.2 itself stops with a segmentation fault at
  the first step where LW radiation runs without SW (`rrtmg_lwrad` reads `xlat_p`, which only
  `allocate_radiation_sw` allocates). `config_bucket_update` 00:50:00 with the Registry bucket sizes (RGCDBK,
  RGCPCDBK) is refused: no bucket fills in those runs, so they do not verify the bucket alarm (the same run without
  it writes the same files).
- **RGOS*, RGCPOS* (RGOFF's switches one at a time).** RGOFF's package with one of its switches and the other
  switches at the suite's schemes and Registry defaults: the convection off (RGOSCU), the GWDO off (RGOSGW),
  `config_radt_cld_scheme = 'off'` / `cld_incidence` (RGOSCLD), `config_sfc_albedo = false` (RGOSALB),
  `config_sfc_snowalbedo = false` (RGOSSNO), `config_ysu_pblmix = true` (RGOSYSU); RGCPOS* the first five with
  `convection_permitting` on RGCPOFF's package. The CPU build matches `mpas842-dbl-rgos{a,b,c}-001` and
  `rgcpos{a,b,c}-001` (FP64) and the FP32 build `mpas842-sgl-rgos{a,b,c}-001` and `rgcpos{a,b,c}-001` at steps 0
  through 10, in the 24 h forecast and in the restart run from 12:00. Only one switch alone or RGOFF's whole set is
  accepted; two to five of RGOFF's six switches together (two to four of RGCPOFF's five), a single switch on several ranks and `config_ysu_pblmix = true` with
  lateral boundaries are refused. The GPU twins passed on an A100.
- **RGTHA (aerosol-aware Thompson).** RG's mesh with MPAS's generated default namelist and streams and
  `config_microp_scheme = 'mp_thompson_aerosols'`: MPAS's Thompson scheme with its aerosol-aware paths (droplet
  activation from `CCN_ACTIVATE_DATA`, DeMott and Koop ice nucleation, wet scavenging, `src/physics/mp_thompson.hpp`),
  the aerosol scalars `nc`, `nifa`, `nwfa`, MPAS's initial aerosol profiles, and the RRTMG shortwave aerosol optics of
  `aer_opt = 3` (`gt_aod`, `calc_aerosol_rrtmg_sw`, `src/physics/ra_rrtmg_sw_aerosols.hpp`). Against
  `mpas842-dbl-rgtha-001`: steps 0 through 10 (220 variables), the 24 h forecast (16 files, 2121 variables) and the
  restart run from the 12:00 checkpoint (9 files, 1162 variables). RGTHAG is RGTHA with an init made by
  init_atmosphere with NCAR's GOCART aerosol climatology (`QNWFA_QNIFA_SIGMA_MONTHLY.dat`): `nwfa` and `nifa` of the
  init are non-zero, so the model keeps them (the "climatological GOCART data" branch of
  `init_thompson_aerosols_forMPAS`), compared against `mpas842-dbl-rgthag-001` with the same counts.
  FP64 CPU comparisons also include RGCPTHAG (`convection_permitting` with RGTHAG's init, steps,
  forecast and restart from 12:10, `mpas842-dbl-rgcpthag-001`) and RGTHAGP4 on four ranks
  (`mpas842-dbl-rgthagp4-001`). See [cold starts and restart limits](VERIFICATION.md#refusals-added-in-12).
  A limited-area run with
  `mp_thompson_aerosols` stays refused (a scheme override), so `lbc_nwfa` / `lbc_nifa` are never read.
- **RGCPTHA (aerosol-aware Thompson with `convection_permitting`).** RGCP24 with `config_microp_scheme =
  'mp_thompson_aerosols'`: RGTHA's microphysics, scalars and shortwave aerosol optics, and the MYNN PBL's mixing of
  `nc`, `nifa` and `nwfa` (the qnc, qnwfa and qnifa solvers of `mynn_tendencies` with their mass flux,
  `src/physics/bl_mynn.hpp`; the copies of `MPAS_to_physics`, `pbl_to_MPAS` and `physics_get_tend`). Grell-Freitas
  does not read the aerosols. Against `mpas842-dbl-rgcptha-001`: steps 0 through 10 (220 variables), the 24 h
  forecast (19 files, 2262 variables) and the restart run from the 12:10 checkpoint (7 files, 984 variables).
- **RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM (single scheme changes with `convection_permitting`).**
  RGCP24 with one scheme in place of the suite's: Kain-Fritsch, the original Tiedtke or the New Tiedtke convection
  (for Grell-Freitas), Noah-MP (for Noah), the Thompson cloud fraction (for `cld_fraction`), the CAM longwave and
  shortwave radiation (for RRTMG). No port was needed: the schemes run the drivers RGKF, RGTDK, RG24, RGNMP, RGCFT and
  RGCAM verify, here with Thompson, MYNN and the MYNN surface layer. Against `mpas842-dbl-rgcp*-001` (cppmpas-data
  `ci/rgcpsc`): steps 0 through 10, the 24 h forecast and the restart run to 24:00 (from the 12:10 checkpoint; RGCPCAM
  from 12:00): 187 step variables each; forecast and restart files/variables RGCPKF 19/2220 and 7/960, RGCPTDK and RGCPNTK 19/2217 and 7/957, RGCPNMP 19/2292 and 7/1032, RGCPCFT 19/2227 and 7/967, RGCPCAM 20/2564 and 9/1177. Each is accepted alone (also on a restart), on one rank only.
- **RGCPYSU, RGCPYSO, RGMYNN (the PBL / surface-layer pairs no suite runs).** MPAS ties the surface layer to the
  PBL (`mpas_atmphys_control.F:292-310`: MYNN always runs the MYNN layer, YSU only an MM5 layer). RGCPYSU and RGCPYSO
  are RGCP24 with the YSU PBL and the revised or the original MM5 surface layer (Thompson and Grell-Freitas, which
  reads YSU's `kpbl` and tendencies); RGMYNN is RG24 with the MYNN PBL and so the MYNN layer (WSM6 and the New
  Tiedtke; the `bl_mynn_in` package adds `ni` to WSM6's scalars). No port was needed: the drivers dispatch on the
  scheme. Against `mpas842-dbl-rgcpysu-001`, `-rgcpyso-001`, `-rgmynn-001` (cppmpas-data `ci/rgpbl`): steps 0 through
  10, the 24 h forecast and the restart run from 12:10 to 24:00: RGCPYSU and RGCPYSO 187 step variables, 19/2202 and
  7/942; RGMYNN 176, 19/2203 and 7/949. Each is accepted alone (also on a restart), on one rank only.
- **RGRE, RGCPRE (the microphysics' effective radii).** `config_microp_re = true`: the microphysics computes
  `re_cloud`, `re_ice` and `re_snow` (WSM6's `mp_wsm6_effectRad_run`, `src/physics/module_mp_wsm6.cpp`; Thompson's
  `calc_effectRad`, `src/physics/mp_thompson.hpp`) and RRTMG LW and SW use them instead of their own radii, with the
  snow in the cloud optics (`inflg = iceflg = 5`, `src/physics/module_ra_rrtmg.cpp`). RGRE is RG's mesh with MPAS's
  generated default namelist and streams (WSM6); against `mpas842-dbl-rgre-001`: steps 0 through 10 (165
  variables), the 24 h forecast (16 files, 2068 variables) and the restart run from the 12:00 checkpoint (9 files,
  1128 variables). RGCPRE is RGCP24 with the same option (Thompson); against `mpas842-dbl-rgcpre-001`: steps 0
  through 10 (187 variables) and the 24 h forecast (19 files, 2227 variables).
- **RGCAM (the CAM radiation).** `config_radt_lw_scheme = 'cam_lw'` with `config_radt_sw_scheme =
  'cam_sw'` on RG24's set-up (radiation every 30 min, history every 3 h): `camradinit` (the absorptivity and
  emissivity tables of `CAM_ABS_DATA.DBL`, the aerosol optics of `CAM_AEROPT_DATA.DBL`, the ozone and aerosol
  climatologies) and `camrad` (`src/physics/cam`, `src/physics/mpas_atmphys_radiation_cam.cpp`), with the CAM
  absorptivities recomputed every 6 h (`config_camrad_abs_update`) and kept between the radiation steps; they are not
  in the restart stream, so the restart run recomputes them at its start. `tests/cam_column` compares the drivers
  with MPAS's own code built with the reference flags on synthetic columns (identical). Against
  `mpas842-dbl-rgcam-001`: steps 0 through 10 (165 variables), the 24 h forecast (20 files,
  2464 variables) and the restart run from the 12:00 checkpoint (9 files, 1128 variables). The CUDA
  build runs `camrad`'s columns as one kernel (one thread per column, the column's arrays in the column work buffer,
  the tables and the stored absorptivities in managed memory); its GPU tests (`gpu_cam_column` against the CPU port,
  `gpu_dycore_RGCAM_*` against the reference and the CPU build) passed on the A100 at `b4a43b8` and again in the full GPU suite at `058745a`.
- **RGCPRRE (`convection_permitting` restart with the effective radii).** RGCPRE's forecast restarted from its
  12:10 checkpoint to 24:00 with `config_microp_re = true` and the trial's Thompson tables; the first radiation
  step after the restart reads the checkpoint's `re_cloud`, `re_ice` and `re_snow`. The CPU build matches
  `mpas842-dbl-rgcprre-001` in all 967 variables of its 7 stream files (history and diagnostics at 15:10, 18:10
  and 21:10, restart at 24:00). CTest also defines CUDA comparisons with the same reference and the CPU output.
- **RGSND (soundings).** RG24's forecast with `config_sounding_interval = '01:00:00'` and eleven stations in
  `sounding_locations.txt` (MPAS's run directory, the namelist's directory for `cppmpas run`): MPAS's soundings
  (`mpas_soundings.F`: the list-directed stations file, the nearest-cell walk, the alarm and gfortran's formatted
  writes) in `src/core_atmosphere/diagnostics/mpas_soundings.cpp`. The CPU build matches `mpas842-dbl-rgsnd-001` in
  its 19 stream files and, byte for byte, in all 275 sounding files (one per station every hour from 00:00 to
  24:00). Accepted on a cold start with an interval of whole time steps, and only in the configurations a sounding
  run verifies: `mesoscale_reference` with its own schemes (RGSND) or with `cu_kain_fritsch` (RGKFSND, RGKF's
  forecast, `mpas842-dbl-rgkfsnd-001`), and `convection_permitting` with its own schemes (RGCPSND, RGCP24's
  forecast, `mpas842-dbl-rgcpsnd-001`), every other physics option at its Registry default
  (`check_soundings_configuration`). Refused in a restart run, with an interval that is not a whole number of steps,
  without the physics suite, with `config_apply_lbcs`, and with any other scheme, an override set (RGSST, RGOV,
  RGOFF and their `convection_permitting` sets), CAM, `config_microp_re`, OML, the IAU or another option value. A stations file whose two MPAS reading passes would disagree (or that stops MPAS: a name
  longer than 10 characters, a blank line before a station, fewer than three values, repeat counts, slashes) is an
  error; a missing file gives MPAS's log line and no soundings. CTest also defines CUDA comparisons.
- **RGOML (the 1-d ocean mixed layer).** `config_oml1d = true` with `mesoscale_reference`: MPAS's
  `driver_oml1d` after the surface layer on the water cells (`src/physics/mpas_atmphys_driver_oml.cpp`,
  `src/physics/sf_oml.hpp`), which sets `sst` and `skintemp` to the mixed layer's temperature, and its cold-start
  initialisation from `sst` with `config_oml_hml0 = 30` m. RG24 with the option; against `mpas842-dbl-rgoml-001`:
  steps 0 through 10 (165 variables), the 24 h forecast (19 files, 2168 variables) and the restart run from the
  12:10 checkpoint to 24:00 (7 files, 920 variables; the mixed layer's state goes through the checkpoint).
  `config_oml_hml0`, `config_oml_gamma` and `config_oml_relaxation_time` are accepted only at their Registry
  defaults. CTest also defines CUDA comparisons with the same reference and the CPU output.
- **RGOVL*, RGMPT, RGNMIC, RGGRN (single physics options).** Each value alone with `mesoscale_reference` on RG24's
  package: `config_radt_cld_overlap` `'none'`, `'random'`, `'maximum'`, `'exponential'` and `'exponential_random'`
  (RGOVLN, RGOVLR, RGOVLM, RGOVLE, RGOVLX), `config_radt_cld_dcorrlen = 'latitude_varying'` with the two exponential
  overlaps (RGOVLEL, RGOVLXL; MPAS reads it only with them), `config_microphysics_top = 15000.` (RGMPT: no
  microphysics above the level it sets), `config_n_microp = 3` (RGNMIC: MPAS 8.4.2 reads the option nowhere) and
  `config_greeness_update = '05:00:00'` (RGGRN). The McICA generators of the RRTMG kernels
  (`src/physics/module_ra_rrtmg.cpp` mcica_subcol) compute the exponential overlap's alpha through libmvec's 2-lane
  exp, as MPAS's -O3 does. Against `mpas842-dbl-rgovl-001`, `-rgove-001` and `-rgmpg-001`: steps 0-10 and a 6 h
  forecast (7 files) per case; RGGRN a 30 h forecast (23 files; the update at 25:00 reads the next day) and the
  restart run from 15:10 to 30:00 (9 files; the alarm anchored at the restart time). Other values, two of these
  options together, a restart with any of them but RGGRN's, and any of them with another single change, an override
  set, OML, IAU, `config_microp_re`, soundings or `convection_permitting` are refused, as are
  `config_greeness_update = 'none'` (MPAS stops reading its interval) and `config_frac_seaice = false` (MPAS 8.4.2
  stops in `seaice_to_MPAS` on a mesh with sea ice). CTest also defines CUDA comparisons.
- **RGIAU (incremental analysis update).** RG's `mesoscale_reference` package with `config_IAU_option = 'on'` and
  the default 6 h window (`mpas_atm_iau.F` in `src/core_atmosphere/atm_iau.cpp`): the increments of the `iau`
  stream (`x1.10242.AmB.<time>.nc`, read once at the start, on a restart at the restart time) are added to the
  physics tendencies of the first 36 steps. The CPU build matches `mpas842-dbl-rgiau-001` in steps 0-10, in all
  1928 variables of the 12 h forecast's 13 stream files, and in all 712 variables of the 5 files of the restart run
  from 03:10, inside the window (MPAS's step counter starts again at 1 there, so the increments are added for
  another 6 h). Refused: any other option value or window, another physics suite, a single scheme change or an
  override set, `config_microp_re`, soundings, `config_apply_lbcs`, and an increment file with more than one record
  or a missing field. CTest also defines CUDA comparisons.
- **RGXLW, RGXMP, RGXLSM, RGCPXLW, RGCPXMP, RGCPXLSM (one scheme off) and RGMY2 (MYNN closure 2.0).** The longwave
  radiation, the microphysics or the land surface `'off'`, each alone with either suite on RG24's or RGCP24's set-up:
  steps 0-10 and a 6 h forecast. With the microphysics off MPAS reads the inactive qr / qs / qg through index -1
  (`mpas_atmphys_interface.F:316-332`), which the port reproduces. Refused: two of them together, a restart, any
  other change, several ranks, a limited-area mesh; the shortwave radiation off (MPAS: SIGSEGV in `rrtmg_lwrad`,
  `xlat_p` unallocated), the PBL off (SIGSEGV in `driver_gwdo`, `kpbl` never written) and the surface layer off with
  `bl_mynn` (SIGSEGV in `sfclayer_from_MPAS`, sfclayer package off). `config_mynn_closure = 2.0`: MPAS compares the
  closure only with 2.5 and 3.0, so it runs 2.5's branches; accepted alone, like the other MYNN sets.
  **The microphysics off on the GPU.** MPAS's `qr => scalars(index_qr,:,:)` with `index_qr = -1` reads, for
  level k of cell i, the element two places before `scalars(1,k,i)`: the second-to-last active scalar of level k-1
  (of the top level of cell i-1 when k = 1), which is `qc` with `mesoscale_reference` (scalars qv, qc, qi) and `qs`
  with `convection_permitting` (qv, qc, qi, qs, ni); for k = i = 1 it is the 8 bytes 16 before the array, the
  `prev_size` word of glibc's malloc chunk header (0 for a chunk glibc maps with mmap), which the x1.10242 references
  read as 0. The port computes the same flat offset in the same Fortran-order array on both backends (`FView::offset`
  in managed memory on the GPU, no copy or other layout) and returns +0.0 for the element before the array without
  reading memory, so the CPU and the GPU take the same value, deterministically; the microphysics off stays accepted
  on both (its GPU tests passed at `058745a`). The check requires 10,242 cells and 55 levels.
  It does not identify the x1.10242 reference mesh. A different allocation can change what MPAS reads.
- **RGMYL, RGMYP, RGMYM, RGMYB, RGMYC, RGMYT (the MYNN options).** The `config_mynn_*` values MPAS's MYNN PBL
  implements, with `convection_permitting` on RGCP24's set-up (`src/physics/bl_mynn.hpp`): the original and BouLac
  mixing lengths, the level-3 closure (prognostic `tsq`, `qsq`, `cov`), cloud PDFs 0 and 1, the Kansas stability
  functions, the top-down cloud-radiation TKE source, EDMF off, its momentum and TKE transport and its output, the
  TKE budget, total-water mixing, cloud and number-concentration mixing off, no scale awareness, no dissipative
  heating, and `config_mynn_tkeadvect` (MPAS takes the TKE from `qke_adv`, which it never writes). Steps 0-10 and a
  6 h forecast per set (RGMYL, closure 3.0: 2 h, as MPAS's own 6 h forecast with it stops near 03:00), RGMYT also
  its restart run. History also includes the MYNN fields and the TKE budget. RGMYL, RGMY2 and RGMYT
  each change one value. Partial sets of multiple changes are refused. Of the changed sets, RGMYT alone
  permits restart. `config_mynn_edmf_dd = 1` is refused because MPAS's DDMF_JPL starts from an unset
  value at every stratocumulus top. The column check
  (`tests/mynn_column`) runs the sets and single options against MPAS's own code. CTest also defines CUDA
  comparisons.
- **RGUGWP and RGNGW (NOAA-GSL UGWP drag).** RG24 with `config_gwdo_scheme = 'bl_ugwp_gwdo'`: `bl_ugwp_run` of the
  UGWP external pinned by MPAS (c1c893e) in `src/physics/bl_ugwp.hpp` (mesoscale, blocking, small-scale and form drag)
  and MPAS's driver branch and `ugwp_oro_data_in` stream (`src/physics/mpas_atmphys_driver_ugwp.cpp`; the file the
  init writes with `config_native_gwd_gsl_static = true` from NCAR's `topo_ugwp` data). RGNGW adds
  `config_ngw_scheme = true` (`ugwpv1_ngw_init` / `ugwpv1_ngw_run`, NCAR's `ugwp_limb_tau.nc`, in
  `src/physics/ugwp_ngw.{hpp,cpp}`, with libmvec's 2-lane `exp` and `sin` where gfortran vectorises) and
  `config_ugwp_diags = true` (the `diag_ugwp` stream). Steps 0-10, the 24 h forecast and the restart run from 12:10
  are compared with `mpas842-dbl-rgugwp-001` and `mpas842-dbl-rgngw-001`. Accepted only with `mesoscale_reference`
  and RG24's options, the NGW only together with the diagnostics, `config_knob_ugwp_tauamp` at its default and grid
  spacings of at least 13 km (the tapered branch has no reference). CTest also defines CUDA comparisons.
- **RGXT (the physics clock past 24 h).** RG's package with a 588 s time step, run for 24:10:24. MPAS passes the
  physics the seconds since the start modulo one day (`mpas_atm_core.F:1027-1029`), and the port does the same.
  The CPU build matches `mpas842-dbl-rgxt-001` at steps 0 through 10 (165 variables) and in all 1,475 variables of
  the forecast's 12 files. CTest defines no CUDA comparison for RGXT.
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
  floating-point min / max instructions in SASS and in PTX when present. ptxas can also fold a plain comparison and
  select into a min / max instruction: for `sm_80` and later it did so for float clamps, and for `sm_120` nvcc merged
  MYNN's `sqc > 0 || sqi > 0` into one `max.f64` in 1.0.x. The FP32 device code makes its float comparisons in the
  integer domain (`CPPMPAS_LT32` ... in `src/core/minmax.hpp`; `gpu_cmp32_fp32` checks them against the host), and
  the MYNN site uses order-preserving comparisons in both precisions. `gpu_no_fp_minmax_fp32` checks the FP32
  library and `cppmpas_fp32_gpu`, and since 1.2 both checks also scan the MPI with CUDA executables. Both pass on
  `sm_120` at `058745a` and at `eeab4b21`.
- **Idealized cases.** MW (mountain wave), JW (Jablonowski–Williamson baroclinic wave) and SC (supercell with
  Kessler microphysics) match on the CPU and GPU for the 57 initdump fields per case, the tested initial
  restart-stream fields, and the checked fields at steps 0 through 10.
  - MW matches the checked output fields at 30 and 60 min and the restart fields at 00:30:06. A run that
    reads that restart matches the checked output fields at 01:00:00.
  - JW matches the checked output fields at 24 h and the restart fields at 24:07:30.
  - SC matches the checked output fields at 30 min and the restart fields at 00:30:03. A run that reads that
    restart (Kessler's `rainnc` from the checkpoint) matches the checked output fields at 01:00:00.
- **SCLES, SCTKE (LES models).** SC with `config_les_model = '3d_smagorinsky'` (SCLES) and
  `'prognostic_1.5_order'` with the prognostic `tke`, `config_les_surface = 'specified'` (heat and moisture flux,
  drag coefficient) and `config_mix_scalars = true` (SCTKE): `calculate_n2`, `les_models` and the LES fluxes of
  `mpas_atm_dissipation_models.F` in `src/core_atmosphere/atm_dissipation_models.cpp`. The CPU build matches
  `mpas842-dbl-scles-001` and `mpas842-dbl-sctke-001` at steps 0 through 10 (`tke` included), the checked output
  fields at 30 min and the restart fields at 00:30:03, and a run restarted from that checkpoint matches the checked
  output fields at 01:00:00. Only these two option sets are accepted, with no physics suite, Kessler,
  `config_mix_full = false` and the coupled transport; `config_les_surface = 'varying'` (the surface layer's
  `ustm`, `hfx`, `qfx`) and `config_mix_scalars = true` without an LES model are refused. CTest also defines CUDA
  comparisons.
- **RG120, RGV48.** Both builds match steps 0 through 10 and the forecast streams on the 120 km x1.40962
  mesh (RG120) and the 240–48 km x5.30210 variable-resolution mesh (RGV48), and the longer forecasts RG120L
  (48 h) and RGV48L (12 h). With `config_h_ScaleWithMesh = .true.`, the FP64 build refuses an odd number of cells
  when the last cell's `meshDensity` differs from 1 (the FP32 build's rule is under
  [FP32 verification](VERIFICATION.md#fp32)).
- **RGL (limited area).** Both builds match steps 0 through 10 and the 24 h forecast against `mpas842-dbl-rgl-001`
  on a 3,621-cell region cut from x1.40962. The CPU also matches the checked initial fields. With
  `config_apply_lbcs = .true.`, the `lbc_in` stream requires `packages="limited_area"`,
  `filename_interval="input_interval"` and an input interval that is a whole multiple of the time step (6 h in RGL).
  The port refuses lateral boundaries with coupled dynamics and transport, or scalar advection disabled.
- **RGLR (limited-area restart).** RGL's forecast with the restart every 9 h, restarted from its 09:00 checkpoint
  (between the 06:00 and 12:00 boundary records) to 24:00. The restart stream holds no boundary field: the run reads
  the `lbc_in` records again, timed from the stream's `reference_time` (RGLR: the forecast's start), so the first
  read is the 06:00 record and the first step's the 12:00 one. The CPU build matches `mpas842-dbl-rglr-001` in the
  24 h forecast (16 files, 2068 variables) and the restart run (11 files, 1336 variables); MPAS's own restart run
  equals its forecast there (`continuity.txt`). `reference_time` is accepted on the `lbc_in` stream only, at or before the start, a whole number of time steps
  before it, and on a cold start only at the start. CTest also defines CUDA comparisons of the restart run.
- **The clock in a leap year (RGLY).** RG's package from 2024-02-28 18 UTC: the forecast ends by `config_stop_time`
  (`config_run_duration = 'none'`) at 2024-02-29 18 UTC, and the restart run takes its start time from the forecast's
  `restart_timestamp` (`config_start_time = 'file'`; `cppmpas run` reads it from the namelist's directory or from
  `--restart-timestamp`), with the duration and the matching stop time, from February 29 06:10 into March 1 (the
  physics' julian day after February 29). Every date computation goes through one gregorian calendar
  (`src/core/mpas_timekeeping.cpp`). Both runs match `mpas842-dbl-rgly-001` in every file and variable (forecast
  19 files, 2,168 variables; restart run 15 files, 1,752 variables) on the CPU; CTest also defines CUDA comparisons.
- **RGCPL, RGCPLR (limited area with `convection_permitting`).** RGL and RGLR with Thompson, MYNN and Grell-Freitas
  and the trial's Thompson tables, on RGL's lbc files (init_atmosphere writes `lbc_qv`, `lbc_qc` and `lbc_qr`; the
  boundary values of qi, qs, qg, ni and nr stay 0, with MPAS's warning). The CPU build matches steps 0 through 10
  (187 variables) against `mpas842-dbl-rgcpl-001`. CTest uses that archive for RGCPL's 24 h forecast
  (15 files, 1823 variables). It compares RGCPLR's forecast (16 files, 2160 variables) and restart
  from 09:00 (11 files, 1387 variables) against
  `mpas842-dbl-rgcplr-001`, and defines CUDA comparisons of RGCPL's forecast and RGCPLR's restart run. A limited-area
  run (cold start or restart) is accepted with `mesoscale_reference` or `convection_permitting` and the suite's own
  schemes only; no physics (`'none'`) and every scheme override are refused.
- **MPAS's own default configuration (RGDEF, RGDT; both builds).** `cppmpas run` takes the namelist.atmosphere and
  streams that MPAS's `namelist_gen` and `streams_gen` generate (dt 720 s, `config_len_disp` from the mesh, 6 h
  history, 3 h diagnostics, the daily restart) on the x1.40962 mesh, changed only in the start time and a 24 h run,
  and matches `mpas842-dbl-rgdef-001` in every file and variable; RGDT (dt 480 s, a 09 UTC start) matches
  `mpas842-dbl-rgdt-001`. `config_dt` takes whole seconds from 1 to 86400, the start time is
  `YYYY-MM-DD_hh:mm:ss` with valid fields of the gregorian calendar, or `'file'` (RGLY), and the run duration takes
  `[D_]hh:mm:ss`, `mm:ss` or `ss`, or `'none'` with a stop time (RGLY), and must cover a positive whole number of steps. `config_len_disp` takes any finite value (in the FP32 build, finite as a float; zero
  or negative uses the mesh's `nominalMinDc`), `config_block_decomp_file_prefix` takes any quoted string (unused on
  one rank), and the output intervals can vary. Physics schemes may be named explicitly when both the resolved
  schemes and the surface-layer package match a verified configuration (src/core/namelist.cpp). Every other
  namelist value still needs a verified port.
- **Several MPI ranks (CPU, `cppmpas_mpi`, CMake option `CPPMPAS_MPI`).** `mpiexec -n N cppmpas_mpi run ...
  --partition <config_block_decomp_file_prefix>N` builds each rank's block as MPAS does (owned cells ascending, two
  halo layers of cells sorted, edges and vertices first seen with the first layer's ghosts reversed, three halo
  layers), exchanges the halos at MPAS's call sites with the layers of `mpas_atm_halos.F`, and rank 0 writes the
  owned elements of every rank in global order. MW, JW and SC on 2 and 4 ranks match MPAS's own runs on as many
  ranks (`mpas842-dbl-{mw,jw,sc}p{2,4}-001`, the steps and the forecast's restart and history), whose values equal
  the one-rank references'. RG's `mesoscale_reference` physics runs on several ranks too (the physics on the owned
  cells, the exchange groups `physics:blten` / `physics:cuten`, the reduction of `physics_compatibility_check`, the
  isobaric diagnostics' `pressure_p` exchange, the physics fields read from the global file records): RG on 2 and 4
  ranks (`mpas842-dbl-rgp{2,4}-001`: the steps and the forecast with `--streams`, its checkpoint written from the
  ranks' owned elements), RG24 and the restart RGR24 on 2 and 4 ranks (`mpas842-dbl-rgr24p{2,4}-001`: the restart
  run reads the checkpoint MPAS wrote on as many ranks); RGCP's `convection_permitting` physics (Thompson,
  Grell-Freitas, MYNN) on 4 ranks from an init file (`mpas842-dbl-rgcpp4-001`: the steps and the forecast), RGCP24's
  24 h forecast and the `convection_permitting` restart from its 12:10 checkpoint on 4 ranks
  (`mpas842-dbl-rgcprp4-001`); the limited-area RGL (steps) and RGLR (forecast and restart) on 4 ranks
  (`mpas842-dbl-rgl{,r}p4-001`: the lbc_in fields of each block element read from their global records, the
  specified and relaxation zones over the owned cells and edges, mpas_atm_time_integration.F:7836-8504); and RG's
  single changes on 4 ranks: CAM's radiation (`mpas842-dbl-rgcamp4-001`; `mxaerl` the maximum over the ranks,
  mpas_atmphys_camrad_init.F:479-480, each column's libmvec lane from its index in 1..nCellsSolve), the ocean mixed
  layer (`mpas842-dbl-rgomlp4-001`), the IAU (`mpas842-dbl-rgiaup4-001`: the increments of each block element, added
  over the owned edges and cells, mpas_atm_iau.F:242-283) and the soundings (`mpas842-dbl-rgsndp4-001`: each rank
  searches its block from its last cell and writes the stations whose nearest cell there is owned,
  mpas_soundings.F:181-205, 272). MPAS's
  own N-rank RG differs from its one-rank run, and the
  port follows the N-rank run: a loop over the physics' columns its..ite = 1..nCellsSolve that gfortran vectorises
  with libmvec runs its odd last column with the scalar libm function, so on a rank that owns an odd number of cells
  the last owned cell takes the scalar path where one rank takes a 2-lane call. In RG on 4 ranks (2561 cells on ranks 0
  and 1) the first such difference is the surface layer's `thcon = (p1000mb*0.001/pl)**rovcp` (sf_sfclayrev.F90:258,
  loop 30, `_ZGVbN2vv_pow`) at cell 10230 (rank 0's last) in step 2: hfx, qfx, ust, then YSU's tendencies there, which
  the dynamics spreads within 21 cells in that step; then WSM6's diffac / venfac (mp_wsm6.F90:850-856) at cell 10236
  (rank 1's last). `updraft_helicity_max` at 00:00 differs through the vertex loop's scatter-add order
  (mpas_convective_diagnostics.F:169-173: the block's local vertex order). Four-rank comparisons with
  MPAS cover different phases by case. They include the single scheme changes of `mesoscale_reference` (Kain-Fritsch,
  Noah-MP, the Thompson cloud fraction, the MM5 surface layer, the original Tiedtke, `mp_thompson_aerosols` with the
  aerosols' initial minimum and maximum over the ranks, mpas_atmphys_init_microphysics.F:176-177, 207-208;
  `mpas842-dbl-rg{kf,nmp,cft,sfc,tdk,tha}p4-001`), `config_microp_re` with either suite (`rgrep4`, `rgcprep4`,
  `rgcprrep4`), the RGSST / RGOV / RGOFF sets with either suite (`rg{sst,ov,off}p4`, `rgcp{sst,ov,off}p4`; the
  'surface' stream read per block element, `--sfc-streams` too). RGCPRE covers steps and forecast,
  RGCPRRE forecast and restart. RGSND and RGCPSND (`rgsndp4`, `rgcpsndp4`) cover forecasts and
  soundings. Sounding restarts are refused. Tests also cover the dycore's restart (MW on 2 and 4 ranks from the checkpoint MPAS wrote on as many ranks,
  against its forecast's 01:00 history). Still refused on several ranks: LBCs with anything but RG's own options or
  without the physics suite, and every command other than `run`; and the options verified on one rank only: the
  `config_mynn_*` options (RGMY*), the cloud overlap and decorrelation length (RGOVL*), `config_microphysics_top`
  (RGMPT), `config_n_microp` (RGNMIC), the greenness cadence (RGGRN), `mp_thompson_aerosols` with
  `convection_permitting` (RGCPTHA) and the other single scheme changes of `convection_permitting` (RGCPKF, RGCPTDK,
  RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM), every `config_noahmp_iopt_*` value other than the Registry default
  (RGNMA ... RGNMH), `config_urban_physics = true` (RGURB), the PBL / surface-layer pairs (RGCPYSU, RGCPYSO,
  RGMYNN), UGWP (RGUGWP, RGNGW), one scheme `'off'` (RGXLW .. RGCPXLSM) and MYNN closure 2.0 (RGMY2), RGKFSND's
  soundings (Kain-Fritsch), the LES models (SCLES, SCTKE) and SC's Kessler restart;
  a variable-resolution mesh (meshDensity other than 1), a rank count other than 2 and 4 (MPAS's own N-rank runs; the
  partition decides each rank's libmvec tails, the operands of the reductions and the soundings' owner ranks) and a
  `config_block_decomp_file_prefix` with a directory. On 2 ranks only what the 2-rank references run (MW, JW, SC, RG,
  RG24 and RGR24's restart): the physics suite only with RG's options (`mesoscale_reference`, its own schemes, every
  other option at its Registry default, no soundings, no limited-area mesh); every other configuration above is
  verified on 4 ranks only.
  The soundings run only in the configurations of RGSND, RGKFSND and RGCPSND (`check_soundings_configuration`, on
  several ranks RGSND's and RGCPSND's only), and `config_o3climatology = false` is refused with a physics suite (no
  reference runs it).
- **Several MPI ranks on the GPU (`cppmpas_mpi_gpu`, CMake options `CPPMPAS_MPI` and `CPPMPAS_ENABLE_CUDA`).** The
  GPU build adds checks to those of `cppmpas_mpi`. For example, it rejects lateral boundaries, soundings
  and `convection_permitting` restarts. See [MPI GPU scope and gaps](VERIFICATION.md#known-gaps)
  for the cases compared. Each rank's kernels run on a GPU of its node (rank r on device r modulo the node's
  devices; several ranks share one device). A halo exchange packs the sent elements on the device, the host waits for
  the pack kernels, passes the buffers through MPI (host memory: no CUDA-aware MPI is needed), and an unpack kernel
  writes the received values into the halo elements (src/core/halo.cpp). At 9c9ad20 all 62 tests of
  tests/mpi_gpu.cmake (labels `mpi` and `gpu`) passed with every rank on one NVIDIA L4 (`sm_89`): MW, JW, SC, RG on 2
  and 4 ranks (steps, forecasts, streams), RG24 and RGR24 on 2 and 4 ranks, RGCP on 4, against MPAS's N-rank
  references. MW, JW, SC and RG also compare steps directly with `cppmpas_mpi`. RGCPP4 compares
  187 step variables and 5 files (749 variables) with MPAS. The `CPPMPAS_ASYNC_DELAY` runs cover MWP2 and RGP4.
  Each rank has its own context, stack reservation and managed cache. Two simultaneous 4-rank RG runs
  filled the L4's 22.5 GB. On a shared GPU, a request that would take live and cached bytes above
  90% of a rank's share flushes cached blocks before allocation. Total live memory can exceed the share.
  The column buffer uses up to half the share, subject to a one-column minimum and any
  `CPPMPAS_COLUMN_BUDGET_MIB` setting (`src/core/gpu_budget.hpp`). Kernels with
  the largest local-memory frames (WSM6 and its reflectivity, YSU, the GWDO, the scalar transport, the convective
  diagnostics) take their arrays from the column work buffer, sized by the launch's columns, instead of a frame the
  driver reserves for every resident thread (WSM6: 10382 MiB per rank on an A100-40GB, which 4 ranks could not hold);
  one process on its device runs them as before. Under the budget the launches go in chunks. tests/column_budget.cmake
  runs RG and RGP4 under a 4 MiB budget against MPAS at tolerance 0 (CPU and GPU) and checks the 4-rank stack
  reservation. At `72b3a1f` all 68 tests of tests/mpi_gpu.cmake passed with every rank on one A100-SXM4-40GB, the
  4-rank RG runs included (2,626 MiB per rank at the peak of RG24 on 4 ranks, sampled once a second), and the
  one-rank runs of RGCP, RGRE and RGL under the 4 MiB budget passed 604 of 604 comparisons. At `01e9511` and
  again at `058745a`: all 70 tests passed, and 42 of 42 with delayed launches. No run has used several GPUs, and no GPU run reaches the
  refusal of a stack reservation larger than a rank's share (`stack_fits`, unit-tested).
- **Refused configurations.** The refusals added in 1.2, 1.2.1 and 1.2.2 are listed in the
  [verification results](VERIFICATION.md#refusals-added-in-12) and
  [1.2.1's](VERIFICATION.md#refusals-and-input-forms-added-in-121) and
  [1.2.2's](VERIFICATION.md#refusals-added-in-122); the rest of this item is 1.1.0's. The clock refuses a `config_stop_time` that disagrees with `config_run_duration`, one
  that is not a positive whole number of steps after the start, a stop time in a run without `--streams`, and a
  `restart_timestamp` file in any form other than the one MPAS writes. The streams: a run that would write one file
  name twice (a template coarser than its stream's interval, or two streams naming one file: MPAS appends a record or
  leaves the file) is refused before it writes; an output file that exists before the run is left as it was and not
  written (MPAS's default `clobber_mode`, `never_modify`: an error in the log, the run goes on); a stream named
  `invariant` read at `initial_only` (MPAS's package `no_invariant_stream` off), a 'surface' record 10000 days or more
  before the clock (MPAS finds none and stops) and an `xtime` of that file in a form other than
  `YYYY-MM-DD_hh:mm:ss` are refused. Undefined in MPAS and refused: Thompson's 1 km reflectivity with no level
  midpoint at or above 1 km (as WSM6's), and Noah's vegetated point without leaves (`TRANSP` would read the previous
  point's `PC`). With `mesoscale_reference`, the RGSST switches, RGOV intervals and RGOFF switches are each accepted
  as a complete set or, since 1.2.1 and on one rank, as the parts their references run (RGSU*, RGCD*, RGOS*, above),
  one set at a time. RGKF, RGNMP, RGCFT, RGSFC, RGTDK and RGTHA each change one scheme
  in that suite (RGTHA's change with `convection_permitting` too: RGCPTHA, not with an override set, a `config_mynn_*`
  option or the soundings), `config_microp_re = true` (RGRE; with `convection_permitting`, RGCPRE and its restart RGCPRRE), the
  CAM radiation (`cam_lw` with `cam_sw`, RGCAM), `config_oml1d = true` (RGOML,
  `mesoscale_reference` only) and the cloud overlap, `config_microphysics_top`, `config_n_microp` and
  `config_greeness_update` values of RGOVL*, RGMPT, RGNMIC and RGGRN are single changes too.
  UGWP (`bl_ugwp_gwdo`, RGUGWP; with the NGW and its diagnostics, RGNGW) is one more: with RG24's options only, not
  with any other single change or option above, `convection_permitting`, a limited-area mesh or several ranks.
  The port refuses combinations of these changes with one another or with the RGSST, RGOV or RGOFF sets.
  Both real-data suites require the shortwave radiation, the PBL and the surface layer; the longwave radiation, the
  microphysics or the land surface may be `'off'` only alone, as in RGXLW .. RGCPXLSM (above). With `convection_permitting` the same three sets are accepted the same way (RGCPSST,
  RGCPOV, RGCPOFF; RGCPOFF's set has no `config_ysu_pblmix`, which only YSU reads); that suite also refuses DA cycling.
  Its single scheme changes (RGCPKF, RGCPTDK, RGCPNTK, RGCPNMP, RGCPCFT, RGCPCAM, RGCPTHA) are accepted one at a
  time, not with an override set, `config_microp_re`, the soundings or a `config_mynn_*` option, and Noah-MP only with
  the Registry defaults of `config_noahmp_iopt_*` and without urban physics. Still refused with
  `convection_permitting`: WSM6 or Kessler microphysics, the YSU PBL with any other change (RGCPYSU and RGCPYSO
  alone), the PBL off, two to four of RGCPOFF's switches together (one alone is accepted since 1.2.1), a scheme `'off'` other than as RGCPXLW, RGCPXMP or RGCPXLSM alone,
  and one of `cam_lw` / `cam_sw` alone.
  Also refused (an audit of every accepted single change and pair, in a restart, on a limited-area mesh and on several
  ranks): an option MPAS reads only for a scheme the run does not use (`config_mynn_*` without MYNN,
  `config_noahmp_iopt_*` without Noah-MP, `config_ysu_pblmix` without YSU); RGOV's bucket sizes without the rest of
  its set, and its intervals with the default bucket sizes (except the parts RGCDLW, RGCDRAD, RGCDCU and RGCDPBL,
  since 1.2.1); Noah-MP values of two RGNM* sets, a part of one or one
  value alone (each set is accepted only whole, as are the MYNN sets); without a physics suite, any `&physics` option off MW's, JW's and
  SC's values; the dycore options (`config_split_dynamics_transport` ... `config_print_global_minmax_sca`) other than
  one reference's whole set (RG's with a physics suite, MW's or JW's without microphysics, SC's with Kessler), and
  JW's restart; the LES surface options without an LES model, and surface values other than SCLES's and SCTKE's.

## Mesh and clock limits

Examples of accepted configurations without exact comparisons include changes tested on one mesh
and used on another quasi-uniform mesh. See [additional gaps](VERIFICATION.md#known-gaps).

- **Vertical levels.** A physics suite requires 55 levels and Kessler 40, the counts of their references
  ([since 1.2.2](VERIFICATION.md#refusals-added-in-122); the FP32 build since 1.2.0). The dynamics without physics takes any count from 4;
  its references have 26 (JW) and 70 (MW).
- **Model top.** A physics suite requires the top at 30 km within 1 m, Kessler at 20 km, as in every reference with one
  ([since 1.2.2](VERIFICATION.md#refusals-added-in-122)).
- **Mesh restrictions.** Microphysics off requires 10,242 cells and 55 levels. The references use x1.10242.
  On variable-resolution
  meshes (`meshDensity` other than 1), `check_physics_on_mesh` excludes `convection_permitting`,
  Grell–Freitas, Kain–Fritsch, MYNN, the original MM5 and MYNN surface layers, Thompson cloud fraction
  and UGWP. See [spacing thresholds and rounding margins](VERIFICATION.md#refusals-added-in-12) for
  New Tiedtke and the other schemes. Kain–Fritsch needs cells of 240 km or more on every mesh
  ([since 1.2.2](VERIFICATION.md#refusals-added-in-122)). The vertical mesh check excludes a level at
  or above 50 km, the top of MPAS's `epssm` transition (mpas_atm_core.F:1352-1381; JW's 45 km top runs the transition
  itself, every physics reference's top is at 30 km; atm_compute_damping_coefs). Several ranks and limited-area meshes keep their own restrictions.
- **Clock options.** Start and stop times, `config_run_duration`, `config_dt` and `config_len_disp`
  can vary beyond the tested settings, subject to [calendar checks](VERIFICATION.md#the-year-end)
  and mesh limits.

## CPU and release status

With the Intel `libmvec` preload, `ctest -LE long` selects the short suite and `ctest -L long` the long suite.
See [historical CPU runs](VERIFICATION.md#cpu) and [1.2 results](VERIFICATION.md#cpu-for-the-120-release).

1.2.2: it adds refusals to 1.2.1 and changes no device code; no GPU test was repeated. The release commit's own
full CPU workflow is linked in the release notes. See [1.2.2 results](VERIFICATION.md#122-release).

1.2.1: the full CPU workflow passed at `7b658117` (7,175/7,175 CPU tests). On an A100, its selected
GPU tests passed at the same commit (1,640 FP64, 429 FP32); the full GPU suite was not repeated. See [1.2.1 results](VERIFICATION.md#121-release).

At `4bcb73ab` on a Colab A100 (`sm_80`), the [GPU suite](VERIFICATION.md#cuda-for-the-120-release)
passed, including 86/86 year-end tests, 456/456 FP32 tests and 65/65 more in the FP32 MPI group.
The FP64 MPI groups passed 42/42 short, 42/42 delayed and 28/28 long tests.
The FP32 host checks added at `0f8ff008` ran on CPU alone. See [known gaps](VERIFICATION.md#known-gaps).
