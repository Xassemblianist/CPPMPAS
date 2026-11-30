# Changelog

CPPMPAS is in pre-release development. The current development version is 0.0.1.
The dates below are milestone commit dates.

## Unreleased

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
