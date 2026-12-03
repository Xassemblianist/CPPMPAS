# Changelog

CPPMPAS is in pre-release development. The current development version is 0.0.1.
The dates below are milestone commit dates.

## Unreleased

- **2026-12-02** — Added MPI runs on the CPU (`cppmpas_mpi`, `2cf85f6`): MW, JW, SC, RG and its physics
  configurations, RGCP and the limited-area cases on 2 or 4 ranks. Added the clock (`bee16d0`), soundings
  (`38fb7d4`), CAM radiation (`364ef59`, `a9ea0e9`), the ocean mixed layer (`5b5beb1`), IAU (`11b1efd`),
  limited-area `convection_permitting` (`6f18445`), the LES models (`3f7f817`), the small physics options
  (`233aba8`), the MYNN options (`4df6917`) and aerosol-aware Thompson with `convection_permitting` (`4fa2570`).
  At `b4a43b8`, the full A100 GPU suite passed 2,309 GPU tests and the CPU workflow passed 4,099 CPU tests.
  [Verification results](docs/VERIFICATION.md)
- **2026-12-01** — Added the `convection_permitting` restart (`a1f78d6`), effective radii (`5eb0d4e`,
  `30b3df7`), the override sets with `convection_permitting` (`b774394`) and the limited-area restart
  (`e603b27`).
- **2026-11-30** — Added the original Tiedtke convection, Thompson cloud fraction, original MM5 surface
  layer and aerosol-aware Thompson. The full A100 GPU suite passed at `6fb43ae`, including RGTHA.
  [Verification results](docs/VERIFICATION.md)
- **2026-11-29** — Verified the convection-permitting suite on CUDA (`f28a2ac`) and the larger-mesh cases
  on an A100 (`3915231`). Added limited-area boundaries (`651493c`), surface updates (`62df379`),
  Kain–Fritsch (`f86fa3f`) and Noah-MP (`ab2cbde`).
- **2026-11-28** — Verified real-data restarts with mesoscale physics (`b77ee29`, `8fb35ef`).
  Added GitHub CPU CI using the pinned reference environment (`a76e60a`).
- **2026-11-27** — Verified RG24 forecast streams on CUDA, including device radiation
  (`ae8f129`, `47961a2`).
- **2026-11-26** — Verified initialization and the FP64 dynamical core on the mountain wave,
  baroclinic wave and supercell cases (`4ab6e17`, `fe48279`, `c69df36`, `892e48b`).
