#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The free namelist options and the explicit scheme names (src/core/namelist.cpp free_option_error,
canonical_physics) on variants of MPAS's generated default namelist.atmosphere (tests/namelists/RGDEF, RGDEF's).

`cppmpas namelist` prints every option as the run uses it ("run ...") and as the global attributes write it
("att ..."). An accepted variant must give the listed run values; a variant that respells the physics must give the
same run values as the namelist it respells; a refused variant must fail with the given message.

usage: check_namelist_free.py <cppmpas> <RGDEF namelist.atmosphere> <scratch dir>
       check_namelist_free.py explicit <namelist.atmosphere> <out>   (writes the namelist with the nine
       mesoscale_reference schemes named explicitly, for dycore_run_RG_explicit)
"""
import re
import subprocess
import sys
from pathlib import Path


def sub(pattern, repl):
    def f(text):
        out, n = re.subn(pattern, repl, text, flags=re.M)
        if n != 1:
            raise SystemExit(f"test setup: pattern {pattern!r} matched {n} times")
        return out
    return f


def chain(*fs):
    def f(text):
        for g in fs:
            text = g(text)
        return text
    return f


def physics(suite, **schemes):
    """&physics with config_physics_suite = suite and the given selectors written out."""
    lines = "".join(f"\n    config_{k}_scheme = '{v}'" for k, v in schemes.items())
    return sub(r"config_physics_suite = 'mesoscale_reference'", f"config_physics_suite = '{suite}'{lines}")


MR = dict(microp="mp_wsm6", convection="cu_ntiedtke", pbl="bl_ysu", gwdo="bl_ysu_gwdo", radt_lw="rrtmg_lw",
          radt_sw="rrtmg_sw", radt_cld="cld_fraction", sfclayer="sf_monin_obukhov_rev", lsm="sf_noah")
CP = dict(microp="mp_thompson", convection="cu_grell_freitas", pbl="bl_mynn", gwdo="bl_ysu_gwdo", radt_lw="rrtmg_lw",
          radt_sw="rrtmg_sw", radt_cld="cld_fraction", sfclayer="sf_mynn", lsm="sf_noah")
OFF = {k: "off" for k in MR}
SUITE = {f"config_{k}_scheme": "suite" for k in MR}
NOT_PORTED = "has no verified port"
same = lambda text: text

# (name, variant, expected): expected is a dict of run values ("att <option>": the attribute value), ("same as",
# variant[, run values that differ from that variant's]) or ("refused", message)
CASES = [
    # MPAS's defaults: dt 720 s, config_len_disp 0.0 (from the mesh at init), the start time and a 24 h run
    ("rgdef", same, {"config_dt": "720.0", "config_len_disp": "0.0", "config_start_time": "2026-10-12_00:00:00",
                     "config_run_duration": "1_00:00:00", "config_physics_suite": "mesoscale_reference", **SUITE}),
    ("dt_480", sub(r"config_dt = 720.0", "config_dt = 480.0"), {"config_dt": "480.0"}),
    ("dt_exponent", sub(r"config_dt = 720.0", "config_dt = 7.2d2"), {"config_dt": "7.2e2"}),
    ("start_0900", sub(r"2026-10-12_00:00:00", "2026-10-12_09:00:00"), {"config_start_time": "2026-10-12_09:00:00"}),
    ("start_new_year", sub(r"2026-10-12_00:00:00", "2027-12-31_23:59:59"), {"config_start_time": "2027-12-31_23:59:59"}),
    ("duration_5d", sub(r"'1_00:00:00'", "'5_00:00:00'"), {"config_run_duration": "5_00:00:00"}),
    ("duration_hms", sub(r"'1_00:00:00'", "'06:00:00'"), {"config_run_duration": "06:00:00"}),
    # the clock (core/mpas_timekeeping.hpp): February 29 of a leap year (2024, 2000), 'file', a stop time, no duration
    ("start_leap_day", sub(r"2026-10-12_00:00:00", "2024-02-29_06:10:00"), {"config_start_time": "2024-02-29_06:10:00"}),
    ("start_leap_2000", sub(r"2026-10-12_00:00:00", "2000-02-29_00:00:00"), {"config_start_time": "2000-02-29_00:00:00"}),
    ("start_file", sub(r"'2026-10-12_00:00:00'", "'file'"), {"config_start_time": "file", "att config_start_time": "file"}),
    ("stop_time", chain(sub(r"'1_00:00:00'", "'none'"),
                        sub(r"config_run_duration = 'none'", "config_run_duration = 'none'\n    config_stop_time = '2024-03-01_03:10:00'")),
     {"config_run_duration": "none", "config_stop_time": "2024-03-01_03:10:00"}),
    ("len_disp", sub(r"config_dt = 720.0", "config_dt = 720.0\n    config_len_disp = 60000."), {"config_len_disp": "60000."}),
    ("decomp_prefix", sub(r"'x1.40962.graph.info.part.'", "'x1.163842.graph.info.part.'"),
     {"config_block_decomp_file_prefix": "x1.163842.graph.info.part."}),
    # the soundings' interval (mpas_soundings.F:116-132: 'none' or an interval for mpas_set_timeInterval)
    ("sounding_1h", sub(r"config_sounding_interval = 'none'", "config_sounding_interval = '01:00:00'"),
     {"config_sounding_interval": "01:00:00"}),
    ("sounding_days", sub(r"config_sounding_interval = 'none'", "config_sounding_interval = '1_00:00:00'"),
     {"config_sounding_interval": "1_00:00:00"}),
    ("sounding_mmss", sub(r"config_sounding_interval = 'none'", "config_sounding_interval = '30:00'"),
     {"config_sounding_interval": "30:00"}),
    # explicit names that resolve to a verified suite run as that suite
    ("mr_explicit", physics("mesoscale_reference", **MR), ("same as", same)),
    ("none_explicit_mr", physics("none", **MR), ("same as", same)),
    ("cp_explicit", physics("convection_permitting", **CP), ("same as", physics("convection_permitting"))),
    ("cp_sfclayer_rev", physics("convection_permitting", sfclayer="sf_monin_obukhov_rev"),
     ("same as", physics("convection_permitting"))),
    # the global attributes write the namelist's suite (add_stream_attributes, mpas_subdriver.F:532-557)
    ("none_explicit_att", physics("none", **MR),
     {"config_physics_suite": "mesoscale_reference", "att config_physics_suite": "none"}),
    ("mr_all_off", physics("mesoscale_reference", **OFF), ("same as", physics("none"))),
    ("none_explicit_off", physics("none", **OFF), ("same as", physics("none"))),
    # what MPAS refuses or the port cannot do
    ("dt_zero", sub(r"config_dt = 720.0", "config_dt = 0.0"), ("refused", "config_dt = 0.0 has no verified port: not a positive")),
    ("dt_fraction", sub(r"config_dt = 720.0", "config_dt = 720.5"), ("refused", "config_dt = 720.5 has no verified port: not a whole number")),
    ("start_feb29_2023", sub(r"'2026-10-12_00:00:00'", "'2023-02-29_00:00:00'"), ("refused", "a date or time field out of its range")),
    ("start_feb29_1900", sub(r"'2026-10-12_00:00:00'", "'1900-02-29_00:00:00'"), ("refused", "a date or time field out of its range")),
    ("stop_form", sub(r"'1_00:00:00'", "'1_00:00:00'\n    config_stop_time = 'file'"), ("refused", "config_stop_time = 'file' has no verified port: not of the form")),
    ("stop_feb29", sub(r"'1_00:00:00'", "'1_00:00:00'\n    config_stop_time = '2026-02-29_00:00:00'"), ("refused", "config_stop_time = '2026-02-29_00:00:00' has no verified port: a date or time field")),
    ("start_form", sub(r"'2026-10-12_00:00:00'", "'2026-10-12 00:00:00'"), ("refused", "not of the form YYYY-MM-DD_hh:mm:ss")),
    ("start_month", sub(r"'2026-10-12_00:00:00'", "'2026-13-12_00:00:00'"), ("refused", "a date or time field out of its range")),
    ("start_hour", sub(r"'2026-10-12_00:00:00'", "'2026-10-12_24:00:00'"), ("refused", "a date or time field out of its range")),
    ("duration_zero", sub(r"'1_00:00:00'", "'0_00:00:00'"), ("refused", "not a positive duration")),
    ("duration_fraction", sub(r"'1_00:00:00'", "'0_06:00:00.5'"), ("refused", "fractions have no verified port")),
    ("duration_form", sub(r"'1_00:00:00'", "'6h'"), ("refused", "is not of the form [D_]hh:mm:ss")),
    ("sounding_zero", sub(r"config_sounding_interval = 'none'", "config_sounding_interval = '00:00:00'"),
     ("refused", "config_sounding_interval = '00:00:00' has no verified port: not a positive interval")),
    ("sounding_form", sub(r"config_sounding_interval = 'none'", "config_sounding_interval = '1h'"),
     ("refused", "is not of the form [D_]hh:mm:ss")),
    ("sounding_fraction", sub(r"config_sounding_interval = 'none'", "config_sounding_interval = '00:30:00.5'"),
     ("refused", "fractions have no verified port")),
    ("sounding_none_upper", sub(r"config_sounding_interval = 'none'", "config_sounding_interval = 'NONE'"),
     ("refused", "time interval 'NONE' is not of the form")),
    ("len_disp_inf", sub(r"config_dt = 720.0", "config_dt = 720.0\n    config_len_disp = 1e999"), ("refused", "config_len_disp = 1e999 has no verified port: not finite")),
    ("mr_thompson", physics("mesoscale_reference", microp="mp_thompson"), ("refused", "config_microp_scheme = mp_thompson, config_convection_scheme = cu_ntiedtke")),
    ("none_wsm6_alone", physics("none", microp="mp_wsm6"), ("refused", "config_microp_scheme = mp_wsm6, config_convection_scheme = off")),
    # mesoscale_reference with single schemes off (RGOFF): the canonical spelling is 'off'
    ("mr_gwdo_off", physics("mesoscale_reference", gwdo="off"), {"config_gwdo_scheme": "off"}),
    ("mr_cu_off", physics("mesoscale_reference", convection="off"), {"config_convection_scheme": "off"}),
    ("mr_rgoff", physics("mesoscale_reference", convection="off", gwdo="off", radt_cld="off"),
     {"config_convection_scheme": "off", "config_gwdo_scheme": "off", "config_radt_cld_scheme": "off",
      "config_microp_scheme": "suite"}),
    ("mr_cld_incidence", physics("mesoscale_reference", radt_cld="cld_incidence"),
     ("same as", physics("mesoscale_reference", radt_cld="off"), {"config_radt_cld_scheme": "cld_incidence"})),
    ("mr_pbl_off", physics("mesoscale_reference", pbl="off"), ("refused", "config_pbl_scheme = off")),
    # convection_permitting with the same single schemes off (RGCPOFF)
    ("cp_cu_off", physics("convection_permitting", convection="off"),
     {"config_convection_scheme": "off", "config_physics_suite": "convection_permitting"}),
    ("cp_rgcpoff", physics("convection_permitting", convection="off", gwdo="off", radt_cld="off"),
     {"config_convection_scheme": "off", "config_gwdo_scheme": "off", "config_radt_cld_scheme": "off",
      "config_microp_scheme": "suite", "config_physics_suite": "convection_permitting"}),
    ("cp_cld_incidence", physics("convection_permitting", radt_cld="cld_incidence"),
     ("same as", physics("convection_permitting", radt_cld="off"), {"config_radt_cld_scheme": "cld_incidence"})),
    ("mr_sfclayer_mynn", physics("mesoscale_reference", sfclayer="sf_mynn"), ("refused", "config_sfclayer_scheme = sf_mynn, config_lsm_scheme = sf_noah (sfclayer package on)")),
    ("mr_cld_off", physics("mesoscale_reference", radt_cld="off"), {"config_radt_cld_scheme": "off"}),
    # with bl_mynn MPAS runs sf_mynn whatever the selector says, but 'off' leaves the sfclayer package off
    ("cp_sfclayer_off", physics("convection_permitting", sfclayer="off"), ("refused", "(sfclayer package off)")),
    # one of the longwave radiation, the microphysics and the land surface off with either suite (RGXLW, RGXMP, RGXLSM,
    # RGCPXLW, RGCPXMP, RGCPXLSM); the shortwave radiation off stops MPAS (RGXSW, RGCPXSW)
    ("mr_lw_off", physics("mesoscale_reference", radt_lw="off"), {"config_radt_lw_scheme": "off"}),
    ("mr_mp_off", physics("mesoscale_reference", microp="off"), {"config_microp_scheme": "off"}),
    ("cp_lsm_off", physics("convection_permitting", lsm="off"),
     {"config_lsm_scheme": "off", "config_physics_suite": "convection_permitting"}),
    ("mr_sw_off", physics("mesoscale_reference", radt_sw="off"), ("refused", "config_radt_sw_scheme = off")),
    ("mr_lw_mp_off", physics("mesoscale_reference", radt_lw="off", microp="off"), ("refused", "config_radt_lw_scheme = off")),
    ("unlisted_scheme", physics("mesoscale_reference", lsm="sf_ruc"), ("refused", "config_lsm_scheme = 'sf_ruc' has no verified port")),
    # mesoscale_reference with Noah-MP (RGNMP): sf_noahmp alone is the verified combination
    ("mr_noahmp", physics("mesoscale_reference", lsm="sf_noahmp"), {"config_lsm_scheme": "sf_noahmp"}),
    ("mr_noahmp_cu_off", physics("mesoscale_reference", lsm="sf_noahmp", convection="off"),
     ("refused", "config_convection_scheme = off")),
    # and with convection_permitting (RGCPNMP)
    ("cp_noahmp", physics("convection_permitting", lsm="sf_noahmp"),
     {"config_lsm_scheme": "sf_noahmp", "config_physics_suite": "convection_permitting"}),
    ("cp_noahmp_cft", physics("convection_permitting", lsm="sf_noahmp", radt_cld="cld_fraction_thompson"),
     ("refused", "config_microp_scheme = mp_thompson, config_convection_scheme = cu_grell_freitas")),
    # mesoscale_reference with the Thompson cloud fraction (RGCFT): cld_fraction_thompson alone
    ("mr_cft", physics("mesoscale_reference", radt_cld="cld_fraction_thompson"),
     {"config_radt_cld_scheme": "cld_fraction_thompson"}),
    ("mr_cft_noahmp", physics("mesoscale_reference", radt_cld="cld_fraction_thompson", lsm="sf_noahmp"),
     ("refused", "config_radt_cld_scheme = cld_fraction_thompson")),
    # and with convection_permitting (RGCPCFT)
    ("cp_cft", physics("convection_permitting", radt_cld="cld_fraction_thompson"),
     {"config_radt_cld_scheme": "cld_fraction_thompson", "config_physics_suite": "convection_permitting"}),
    # mesoscale_reference with the MM5 surface layer (RGSFC): sf_monin_obukhov alone
    ("mr_sfc", physics("mesoscale_reference", sfclayer="sf_monin_obukhov"),
     {"config_sfclayer_scheme": "sf_monin_obukhov"}),
    ("mr_sfc_kf", physics("mesoscale_reference", sfclayer="sf_monin_obukhov", convection="cu_kain_fritsch"),
     ("refused", "config_sfclayer_scheme = sf_monin_obukhov")),
    # mesoscale_reference with the original Tiedtke (RGTDK): cu_tiedtke alone is the verified combination
    ("mr_tiedtke", physics("mesoscale_reference", convection="cu_tiedtke"), {"config_convection_scheme": "cu_tiedtke"}),
    ("mr_tiedtke_noahmp", physics("mesoscale_reference", convection="cu_tiedtke", lsm="sf_noahmp"),
     ("refused", "config_convection_scheme = cu_tiedtke")),
    # convection_permitting with cu_tiedtke, cu_kain_fritsch or cu_ntiedtke (RGCPTDK, RGCPKF, RGCPNTK)
    ("cp_tiedtke", physics("convection_permitting", convection="cu_tiedtke"),
     {"config_convection_scheme": "cu_tiedtke", "config_physics_suite": "convection_permitting"}),
    ("cp_kf", physics("convection_permitting", convection="cu_kain_fritsch"),
     {"config_convection_scheme": "cu_kain_fritsch", "config_physics_suite": "convection_permitting"}),
    ("cp_ntiedtke", physics("convection_permitting", convection="cu_ntiedtke"),
     {"config_convection_scheme": "cu_ntiedtke", "config_physics_suite": "convection_permitting"}),
    ("cp_ntiedtke_noahmp", physics("convection_permitting", convection="cu_ntiedtke", lsm="sf_noahmp"),
     ("refused", "config_microp_scheme = mp_thompson, config_convection_scheme = cu_ntiedtke")),
    # mesoscale_reference with the aerosol-aware Thompson (RGTHA): mp_thompson_aerosols alone
    ("mr_thompson_aerosols", physics("mesoscale_reference", microp="mp_thompson_aerosols"),
     {"config_microp_scheme": "mp_thompson_aerosols"}),
    ("mr_thompson_aerosols_kf", physics("mesoscale_reference", microp="mp_thompson_aerosols", convection="cu_kain_fritsch"),
     ("refused", "config_microp_scheme = mp_thompson_aerosols, config_convection_scheme = cu_kain_fritsch")),
    # and with convection_permitting (RGCPTHA): mp_thompson_aerosols alone
    ("cp_thompson_aerosols", physics("convection_permitting", microp="mp_thompson_aerosols"),
     {"config_microp_scheme": "mp_thompson_aerosols"}),
    ("cp_thompson_aerosols_tdk", physics("convection_permitting", microp="mp_thompson_aerosols", convection="cu_tiedtke"),
     ("refused", "config_microp_scheme = mp_thompson_aerosols, config_convection_scheme = cu_tiedtke")),
    # mesoscale_reference with the CAM radiation (RGCAM): cam_lw and cam_sw together
    ("mr_cam", physics("mesoscale_reference", radt_lw="cam_lw", radt_sw="cam_sw"),
     {"config_radt_lw_scheme": "cam_lw", "config_radt_sw_scheme": "cam_sw"}),
    ("mr_cam_lw_only", physics("mesoscale_reference", radt_lw="cam_lw"),
     ("refused", "config_radt_lw_scheme = cam_lw, config_radt_sw_scheme = rrtmg_sw")),
    # and with convection_permitting (RGCPCAM)
    ("cp_cam", physics("convection_permitting", radt_lw="cam_lw", radt_sw="cam_sw"),
     {"config_radt_lw_scheme": "cam_lw", "config_radt_sw_scheme": "cam_sw", "config_physics_suite": "convection_permitting"}),
    ("cp_cam_lw_only", physics("convection_permitting", radt_lw="cam_lw"),
     ("refused", "config_radt_lw_scheme = cam_lw, config_radt_sw_scheme = rrtmg_sw")),
    # the PBL / surface-layer pairs no suite runs (RGCPYSU, RGCPYSO, RGMYNN): convection_permitting with bl_ysu and an MM5
    # surface layer, mesoscale_reference with bl_mynn (sf_mynn whatever the selector says, with the sfclayer package on)
    ("cp_ysu_rev", physics("convection_permitting", pbl="bl_ysu", sfclayer="sf_monin_obukhov_rev"),
     {"config_pbl_scheme": "bl_ysu", "config_sfclayer_scheme": "sf_monin_obukhov_rev",
      "config_physics_suite": "convection_permitting"}),
    ("cp_ysu_mm5", physics("convection_permitting", pbl="bl_ysu", sfclayer="sf_monin_obukhov"),
     {"config_pbl_scheme": "bl_ysu", "config_sfclayer_scheme": "sf_monin_obukhov",
      "config_physics_suite": "convection_permitting"}),
    ("cp_ysu_sf_mynn", physics("convection_permitting", pbl="bl_ysu"),
     ("refused", "config_pbl_scheme = bl_ysu, config_gwdo_scheme = bl_ysu_gwdo")),
    ("cp_ysu_rev_kf", physics("convection_permitting", pbl="bl_ysu", sfclayer="sf_monin_obukhov_rev",
                              convection="cu_kain_fritsch"),
     ("refused", "config_convection_scheme = cu_kain_fritsch, config_pbl_scheme = bl_ysu")),
    ("mr_mynn", physics("mesoscale_reference", pbl="bl_mynn"),
     {"config_pbl_scheme": "bl_mynn", "config_sfclayer_scheme": "suite"}),
    ("mr_mynn_sfclayer_mm5", physics("mesoscale_reference", pbl="bl_mynn", sfclayer="sf_monin_obukhov"),
     ("same as", physics("mesoscale_reference", pbl="bl_mynn"))),
    ("mr_mynn_sfclayer_off", physics("mesoscale_reference", pbl="bl_mynn", sfclayer="off"),
     ("refused", "config_sfclayer_scheme = sf_mynn, config_lsm_scheme = sf_noah (sfclayer package off)")),
    ("mr_mynn_noahmp", physics("mesoscale_reference", pbl="bl_mynn", lsm="sf_noahmp"),
     ("refused", "config_pbl_scheme = bl_mynn, config_gwdo_scheme = bl_ysu_gwdo")),
]


def run(exe, nml):
    r = subprocess.run([exe, "namelist", str(nml)], capture_output=True, text=True)
    out = {}
    for line in r.stdout.splitlines():
        kind, rest = line.split(" ", 1)
        name, _, value = rest.partition(" = ")
        out[(kind, name)] = value
    return r.returncode, out, r.stderr.strip()


def main():
    if sys.argv[1] == "explicit":  # explicit <namelist> <out>: the mesoscale_reference schemes named explicitly
        Path(sys.argv[3]).write_text(physics("mesoscale_reference", **MR)(Path(sys.argv[2]).read_text()))
        return 0
    exe, ref, work = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    work.mkdir(parents=True, exist_ok=True)
    text = ref.read_text()
    bad = 0

    def values(name, f):
        nml = work / f"namelist.free.{name}"
        nml.write_text(f(text))
        try:
            return run(exe, nml)
        finally:
            nml.unlink()

    for name, f, want in CASES:
        code, out, err = values(name, f)
        if isinstance(want, dict):
            got = {k: out.get(tuple(k.split(" ", 1)) if k.startswith("att ") else ("run", k)) for k in want}
            ok = code == 0 and got == want
            msg = err or f"run values {got}"
        elif want[0] == "same as":
            code2, out2, err2 = values(name + ".base", want[1])
            runs = {k: v for k, v in out.items() if k[0] == "run"}
            runs2 = {k: v for k, v in out2.items() if k[0] == "run"}
            runs2.update({("run", k): v for k, v in (want[2] if len(want) > 2 else {}).items()})
            ok = code == 0 and code2 == 0 and runs == runs2 and len(runs) > 100
            diff = sorted(k[1] for k in runs.keys() | runs2.keys() if runs.get(k) != runs2.get(k))
            msg = err or err2 or (f"{len(runs)} run values equal" if ok else f"differ in {diff}")
        else:
            ok = code == 1 and "ERROR:" in err and want[1] in err
            msg = err or f"exit {code}"
        print(f"{'ok  ' if ok else 'FAIL'} {name}: {msg}")
        bad += not ok
    print(f"{len(CASES) - bad}/{len(CASES)} free-namelist cases as expected")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
