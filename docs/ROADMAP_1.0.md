# CPPMPAS 1.0

CPPMPAS 1.0 is the first release that a user can take as "MPAS-Atmosphere v8.4.2, bit for bit, in C++". This page
says what 1.0 contains, what comes after it, and what is left. Every item counts only when a test compares it with
an MPAS reference at tolerance 0.

Target date: **2026-12-20**.

## 1.0 contains

| Area | 1.0 scope | State |
| --- | --- | --- |
| Precision and backends | FP64. CPU (with optional OpenMP) and one NVIDIA GPU (CUDA). | Verified |
| Dycore | Idealized MW, JW and SC. Global uniform and variable-resolution meshes, limited-area meshes with lateral boundaries. | Verified |
| Physics suites | `mesoscale_reference` and `convection_permitting`, each with its own schemes. | Verified |
| Scheme options | Every scheme MPAS v8.4.2 offers in each selector, one change at a time from either suite where MPAS allows it: microphysics, convection, PBL, gravity-wave drag (YSU, UGWP), radiation (RRTMG, CAM), cloud fraction, surface layer, land surface (Noah, Noah-MP and its options, urban). | Mostly verified (checklist) |
| Other options | The override sets (surface updates, cadences and buckets, scheme switches), effective radii, cloud overlap and decorrelation length, MYNN options, OML, IAU, LES, soundings, GOCART aerosol init, the clock (`config_stop_time`, `'file'`, leap years). | Verified, one at a time |
| Restart | Every verified configuration that has state, restarted as MPAS does. | Verified |
| MPI | CPU on several ranks, matching MPAS's own run on the same number of ranks. | Verified on 2 and 4 ranks |
| MPI with CUDA | Several ranks, each on the GPU. | Code done; proof on an L4 only |
| Refusals | Every unverified option or combination stops with a clear error. | In place, reviewed at each merge |
| Release proof | Full CPU CI and full GPU suite on one sha, the full mutation sweep, docs, CHANGELOG, a tagged release and a Zenodo DOI. | To do |

## After 1.0

- Combinations of several changes (for example two scheme changes together, or an option set plus a scheme change).
  1.0 refuses them unless one is verified.
- FP32 builds (MPAS's single-precision build).
- Several GPUs, HIP, and performance work beyond correctness.
- `init_atmosphere` (CPPMPAS reads MPAS's init and boundary files; it does not make them).
- DA cycling with JEDI, `config_frac_seaice = false` (MPAS 8.4.2 itself fails on it), MYNN `edmf_dd`, and the Noah-MP
  options at which MPAS itself stops or reads unset values.

## Left for 1.0

| Item | Effort |
| --- | --- |
| GPU proof of main after the UGWP merge (A100, full suite and GPU mutants) | about 1 day, running |
| MPI with CUDA on an A100 (the L4 proof repeated) | half a day of GPU |
| The last scheme options per selector: YSU with `convection_permitting` (two changes in MPAS), radiation and PBL `off` where MPAS allows them, MYNN closure 2.0 | 1-2 days |
| A refusal review of the whole check (every pair of accepted changes is either verified or refused) | half a day |
| Full mutation sweep (CPU and GPU) and fixing what survives | 1-2 days |
| Docs: README, STATUS, VERIFICATION, QUICKSTART and CHANGELOG at the release sha | half a day |
| Release: tag, GitHub release, Zenodo DOI | half a day |

The GPU steps depend on Colab capacity (FP64 correctness on A100, H100 or G4).
