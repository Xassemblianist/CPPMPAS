# MPAS reference releases

The tests use double-precision MPAS-Atmosphere 8.4.2 releases from [Xassemblianist/cppmpas-data](https://github.com/Xassemblianist/cppmpas-data).
MPAS was built in Debian 13 with gfortran 14.2 and the flags `-O3`, `-fdefault-real-8` and
`-fdefault-double-8`. Each run used one MPI rank. RG and RG24 use the 240 km x1.10242 mesh.
The Intel `libmvec` preload provides the reference vector `log` and `log10` on either CPU vendor.

The size and SHA-256 are for the complete compressed archive. For a split archive, verify the joined archive
against the checksum in the release's `.sha256` asset. Each archive records its runner and build in `provenance.json`.

| Tag | Case | Test coverage or status | Runner CPU vendor | Preload | Archive bytes | Archive SHA-256 |
| --- | --- | --- | --- | --- | ---: | --- |
| [`mpas842-dbl-mw-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-mw-001) | MW mountain wave | Initial state, step files, forecast output and restart checkpoint | AMD | None | 26,920,295 | `264e7da4a84df30762b8802f8db5c0218183e025a722d17ca0f9948855507235` |
| [`mpas842-dbl-mw-003`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-mw-003) | MW mountain wave | Initial-state fields in `initdump.nc` | AMD | None | 27,488,159 | `40decbd87b26ac699236f369c0d4952457f55530ceb65d6d96a8ef799f0ca43d` |
| [`mpas842-dbl-jw-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-jw-001) | JW Jablonowski–Williamson baroclinic wave | Initial state, step files, forecast output and restart checkpoint | see `provenance.json` | None | 1,330,376,772 | `f7c81b6c57d3bfaa767015b690c46c4bd81b664889934415810e8a324d430a75` |
| [`mpas842-dbl-jw-002`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-jw-002) | JW Jablonowski–Williamson baroclinic wave | Initial-state fields in `initdump.nc` | AMD | None | 1,651,734,882 | `11d679fa0e9c4ac62d9145e6d04f2a42f018828b9e5d87d32c6560808e61e74f` |
| [`mpas842-dbl-sc-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-sc-001) | SC supercell with Kessler microphysics | Initial state, step files and restart checkpoint | see `provenance.json` | None | 403,858,595 | `ea47e824a970973f05e907e0ef1cc912ffe816b60df2e59df3360bceca674f39` |
| [`mpas842-dbl-sc-002`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-sc-002) | SC supercell with Kessler microphysics | Initial-state fields in `initdump.nc` and 30 min forecast output | AMD | None | 406,492,518 | `a44918ffb917237ac8db8c4c1dc0275efedd050da7546824c1fd3e0831493c50` |
| [`mpas842-dbl-rg-004`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rg-004) | RG real-data forecast | Step files and 2 h `mesoscale_reference` forecast with history, diagnostics and restart | Intel | Intel `libmvec` | 1,622,029,020 | `59aeab7f5bbfda2cb4aa0b48a6f3d9a2c3686d90f54e76d3945272b1e60b2fba` |
| [`mpas842-dbl-rg24-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rg24-001) | RG24 real-data forecast | 24 h `mesoscale_reference` forecast with history, diagnostics and restart | Intel | Intel `libmvec` | 2,210,029,328 | `59e1eaf8d2d42a4b9e17d62567a0283de349260c2fc61abcca3119264331a372` |
| [`mpas842-dbl-rgr-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgr-001) | RGR restart run | RG's 2 h forecast, then a `mesoscale_reference` restart run from its 01:10 checkpoint to 02:50 with history, diagnostics and restart | Intel | Intel `libmvec` | 1,352,722,570 | `c4720917afbbfed2e2080187fb2378eb07196c1d42562ac2c426f342debc8264` |
| [`mpas842-dbl-rgr24-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgr24-001) | RGR24 long restart run | RG24's 24 h forecast, then a `mesoscale_reference` restart run from its 12:10 checkpoint to 24:00 with history and diagnostics every 3 h (15:10, 18:10, 21:10) and the restart at 24:00 | Intel | Intel `libmvec` | 2,040,511,681 | `6025cb8ae7b3a1881ef01d05fc5bf9bff38a073ffd0519bca7ad2ec241a45d33` |
| [`mpas842-dbl-rg120-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rg120-001) | RG120 real-data forecast, 120-km mesh x1.40962 | Initial-state fields in `initdump.nc`, step files and 2 h 12 min forecast with history, diagnostics and restart | Intel | see `provenance.json` | 5,583,976,721 | `057e2fe53c3acdeafb143b2b0338ea3452f6259dfee7f8ad4e8397fcbe4e316f` |
| [`mpas842-dbl-rg120l-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rg120l-001) | RG120L real-data forecast, 120-km mesh x1.40962 | 48 h forecast with history, diagnostics and restart | AMD | see `provenance.json` | 10,950,679,913 | `22e68c364dc8e72a914ec75c1db4fff9576cdc1763c2bc7e864cb67fd56c2159` |
| [`mpas842-dbl-rgv48-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgv48-001) | RGV48 real-data forecast, 240-48 km variable-resolution mesh x5.30210 | Initial-state fields in `initdump.nc`, step files and 2 h forecast with history, diagnostics and restart | Intel | see `provenance.json` | 4,709,097,135 | `9ebc35a80ef8a8f39faae7d524af6dcf75a68dbdfcbdf2d0de2f32091f068266` |
| [`mpas842-dbl-rgv48l-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgv48l-001) | RGV48L real-data forecast, 240-48 km variable-resolution mesh x5.30210 | 12 h forecast with history, diagnostics and restart | Intel | see `provenance.json` | 3,561,986,876 | `14d9f2e0071604ff273722488c9fd59b96e2b2dfa4d7c5ad737e31abc9ee5cfa` |
| [`mpas842-dbl-rgdef-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgdef-001) | RGDEF, MPAS's own default configuration | 24 h forecast on x1.40962 with the namelist and streams `namelist_gen` / `streams_gen` generate (dt 720 s, `config_len_disp` from the mesh, 6 h history, 3 h diagnostics, the daily restart), changed only in the start time and run duration; Intel run `mpas842-dbl-rgdef-002` is identical | AMD | Intel `libmvec` | 6,577,032,840 | `8b2abfbd2d823c5f65bd93a8de6992a07e756f9b9183026a0ac8dc0e113aa534` |
| [`mpas842-dbl-rgcp120-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgcp120-001) | RGCP120 real-data forecast, `convection_permitting` on x1.40962 | Step files and 24 h forecast (dt 720 s) with history and diagnostics every 3 h and the restart at 12:12; the Thompson tables of the trial; AMD run `mpas842-dbl-rgcp120-002` | Intel | Intel `libmvec` | 8,332,772,535 | `690c5dbdd23d4d7a1a1f4405d51cab09ce943b9e3762aea5f423ef47a2920f78` |
| [`mpas842-dbl-rgdt-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgdt-001) | RGDT, the default configuration with dt 480 s and a 09 UTC start | 6 h forecast on x1.40962 (diagnostics and radiation alarms that are not whole numbers of steps); AMD run `mpas842-dbl-rgdt-002` is identical | Intel | Intel `libmvec` | 5,321,963,870 | `61adf4dc3bca93540ab55dfdee53471e3ab1d3e36d38fc30935d4c6617c3066f` |
| [`mpas842-dbl-rgov-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgov-001) | RGOV, mesoscale_reference with changed physics intervals and the buckets on | 24 h forecast on x1.10242 with RGSST's generated namelist and streams, `config_radtlw_interval` 01:00:00, `config_radtsw_interval` 00:20:00, `config_conv_interval` 00:30:00, `config_pbl_interval` 00:24:00, `config_bucket_update` 00:50:00 (rainc / rainnc 2 mm, radiation 5e6), restart run from 12:00; Intel run `mpas842-dbl-rgov-002` is identical | AMD | Intel `libmvec` | 2,761,150,700 | `e0c39aacfbd7dbaaa5d075359ef0eaa9d6ed662d106a8b86b761849102b72f2c` |
| [`mpas842-dbl-rgoff-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgoff-001) | RGOFF, mesoscale_reference with single schemes off | 24 h forecast on x1.10242 with RGSST's generated namelist and streams, the convection, GWDO and cloud fraction off (cld_incidence), `config_sfc_albedo` and `config_sfc_snowalbedo` false, `config_ysu_pblmix` true, restart run from 12:00; Intel run `mpas842-dbl-rgoff-002` is identical | AMD | Intel `libmvec` | 2,737,410,377 | `ea4b898f38937a1cf004032de43b2b339ff5bbcf3ee9a0e913ff02d07d507171` |
| [`mpas842-dbl-rgnmp-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgnmp-001) | RGNMP, mesoscale_reference with the Noah-MP land surface | 24 h forecast on x1.10242 with RGSST's generated namelist and streams and `config_lsm_scheme = 'sf_noahmp'` (the Registry defaults of the 23 `config_noahmp_iopt_*` options), restart run from 12:00; Intel run `mpas842-dbl-rgnmp-002` is identical | AMD | Intel `libmvec` | 2,753,244,879 | `baae9c0021abc22894b68718a27e2ac558721ef6124bae0ff2a7d745efde7842` |
| [`mpas842-dbl-rgcft-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgcft-001) | RGCFT, mesoscale_reference with the Thompson cloud fraction | 24 h forecast on x1.10242 with RGSST's generated namelist and streams and `config_radt_cld_scheme = 'cld_fraction_thompson'`, restart run from 12:00; Intel run `mpas842-dbl-rgcft-002` | AMD | Intel `libmvec` | 2,756,100,167 | `936db292a8219a7f8cfa80eb9d6be6c3f328e2bb0bfea2443acfc83d7493a100` |
| [`mpas842-dbl-rgsfc-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rgsfc-001) | RGSFC, mesoscale_reference with the original MM5 surface layer | 24 h forecast on x1.10242 with RGSST's generated namelist and streams and `config_sfclayer_scheme = 'sf_monin_obukhov'`, restart run from 12:00; Intel run `mpas842-dbl-rgsfc-002` | AMD | Intel `libmvec` | 2,752,123,446 | `b9ce3e256ca6eb085e5ed0cca13c8b9c3d974f5e043bcef06482ce70dab3fd9a` |
| [`mpas842-dbl-rg-001`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rg-001) | RG real-data forecast | Superseded by `mpas842-dbl-rg-004` | AMD | None | 1,621,879,539 | `5271eaf1f0c5c16a63de5966c14fac33cd87547f69b99a6378cccca7b6c690a9` |
| [`mpas842-dbl-rg-002`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rg-002) | RG real-data forecast | Superseded by `mpas842-dbl-rg-004` | AMD | None | 1,621,879,453 | `afc69bf9276fd753d8b2d48a090bb8357121337138f6e76a676020902afd029c` |
| [`mpas842-dbl-rg-003`](https://github.com/Xassemblianist/cppmpas-data/releases/tag/mpas842-dbl-rg-003) | RG real-data forecast | Superseded by `mpas842-dbl-rg-004` | Intel | None | 1,621,890,528 | `e683d9641141de4c309b834a4aca8a59f04a3b98ed2b15a924fdc072424e7024` |

The superseded RG releases used the runner's system `libmvec`. Their results depend on the runner CPU vendor.

Extract the releases used by the tests into separate tag directories under `CPPMPAS_REFS_DIR`, as named in
[tests/CMakeLists.txt](../tests/CMakeLists.txt). The data repository documents the download and verification steps.
[Fetch a reference](https://github.com/Xassemblianist/cppmpas-data#fetch-a-reference)

## Google Drive mirror for GPU runtimes

A Colab runtime fetches the references from a Google Drive mirror instead of the GitHub release, which can take
hours there. The mirror is the folder `cppmpas-data/<tag>/<asset>` of the rclone remote `cppwrf-drive`
(scope `drive.file`), with every release asset as published, split archives included.
[tools/colab/drive_manifest.tsv](../tools/colab/drive_manifest.tsv) lists each mirrored asset with its size,
the release's SHA-256, the MD5 that Drive reports and its Drive path.

- `tools/colab/drive_fetch.sh REFS TAG ...` runs on the runtime. It copies each tag's assets from Drive (rclone, or
  `--src` a mounted Drive folder) and checks their sizes and SHA-256 against the manifest. It joins the parts and
  checks the archive against `<tag>.sha256`, then extracts into `REFS/<tag>/` and checks the archive's
  `SHA256SUMS`. With `--github`, an asset that fails on Drive comes from the release.
  Pass `REFS` as `CPPMPAS_REFS_DIR`.
- `tools/colab/drive_mirror.py sync` brings the mirror up to date from the workstation. It reads only metadata
  there. The cloud box downloads each missing asset, checks it against the release's SHA-256, uploads it and
  compares Drive's MD5. Assets already on Drive with the recorded size and MD5 are skipped.
  `plan` lists what a sync would copy. `check [--deep]` verifies every manifest row, and `--deep` re-reads the
  Drive copies on the box.
