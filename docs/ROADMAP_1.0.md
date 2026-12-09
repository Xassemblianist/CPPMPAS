# CPPMPAS 1.0

CPPMPAS 1.0 is the FP64 release. Its claim is a verification method: no unexplained bit of difference from the
pinned MPAS-Atmosphere v8.4.2 `PRECISION=double` executable. This page says what 1.0 contains, what comes after
it, and what is left. Every item counts only when a test compares it with an MPAS reference at tolerance 0.

This page is the 1.0 plan, kept as written at 1.0 with its state updated. 1.0.0 (`01e9511`) and
1.0.1 were released on 2026-12-06 (Zenodo concept DOI [10.5281/zenodo.24886515](https://doi.org/10.5281/zenodo.24886515)). 1.1.0
adds the FP32 build. [Verification results](VERIFICATION.md) · [Changelog](../CHANGELOG.md)

## 1.0 contains

| Area | 1.0 scope | State |
| --- | --- | --- |
| Precision and backends | FP64. CPU (with optional OpenMP) and one NVIDIA GPU (CUDA). | Verified |
| Dycore | Idealized MW, JW and SC. Global uniform and variable-resolution meshes, limited-area meshes with lateral boundaries. | Verified |
| Physics suites | `mesoscale_reference` and `convection_permitting`, each with its own schemes. | Verified |
| Scheme options | Every scheme MPAS v8.4.2 offers in each selector, one change at a time from either suite where MPAS allows it: microphysics, convection, PBL, gravity-wave drag (YSU, UGWP), radiation (RRTMG, CAM), cloud fraction, surface layer, land surface (Noah, Noah-MP and its options, urban). | Verified, one at a time |
| Other options | The override sets (surface updates, cadences and buckets, scheme switches), effective radii, cloud overlap and decorrelation length, MYNN options, OML, IAU, LES, soundings, GOCART aerosol init, the clock (`config_stop_time`, `'file'`, leap years). | Verified, one at a time |
| Restart | The configurations with a restart reference, restarted as MPAS does; the restarts [STATUS](STATUS.md) lists as refused stay refused. | Verified |
| MPI | CPU on several ranks, matching MPAS's own run on the same number of ranks. | Verified on 2 and 4 ranks |
| MPI with CUDA | 2 or 4 ranks that share one GPU: MW, JW, SC, RG, RG24 and RGR24 (`mesoscale_reference` with its own schemes), RGCP on 4 ranks. | Verified on one A100 at `01e9511` (70 of 70 tests) |
| Refusals | Every unverified option or combination stops with a clear error, except the two kinds [STATUS](STATUS.md) accepts without a run of exactly that configuration (a verified change on another quasi-uniform mesh size; the free clock and time-step options). | In place; audited over every accepted single change and pair |
| Release proof | Full CPU CI and full GPU suite on one sha, the full mutation sweep, docs, CHANGELOG, a tagged release and a Zenodo DOI. | CPU CI passed at `01e9511` (4,946 tests, run 47456695388); CPU sweep done at `1d7b5d7`; GPU suite passed at `01e9511` (2,500 one-rank tests, 70 MPI with CUDA, 82 of 83 live GPU mutants killed); docs at the tag; tag v1.0.0 |

## After 1.0

- Combinations of several changes (for example two scheme changes together, or an option set plus a scheme change).
  1.0 refuses them unless one is verified.
- FP32 builds (MPAS's single-precision build). FP32 identity is in 1.1.0.
- Several GPUs, HIP, and performance work beyond correctness.
- `init_atmosphere` (CPPMPAS reads MPAS's init and boundary files; it does not make them).
- DA cycling with JEDI, `config_frac_seaice = false` (MPAS 8.4.2 itself fails on it), MYNN `edmf_dd`, and the Noah-MP
  options at which MPAS itself stops or reads unset values.

## Left for 1.0

| Item | State |
| --- | --- |
| GPU proof of `01e9511` on an A100: the full one-rank suite, the delayed-launch sweep, MPI with CUDA and the GPU mutants | Done: every test passed; 82 of 83 live mutants killed (35 caught by its fixture) |
| The last scheme options per selector: YSU with `convection_permitting`, MYNN with `mesoscale_reference`, one scheme `off` where MPAS runs it, MYNN closure 2.0 | Done (`5c523c2`, `c6dfb3c`) |
| A refusal review of the whole check (every pair of accepted changes is either verified or refused) | Done (`e32e86b`, `3247740`) |
| Full CPU mutation sweep and fixing what survives | Done at `1d7b5d7`: 1,149 killed, 2 survive (601, 751), 33 retired |
| Docs: README, STATUS, VERIFICATION, QUICKSTART and CHANGELOG at the release sha | Done at v1.0.0, with the GPU results |
| Release: tag, GitHub release, Zenodo DOI | Done: v1.0.0 and v1.0.1 (2026-12-06), concept DOI 10.5281/zenodo.24886515 |
