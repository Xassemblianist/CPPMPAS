#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Show that the GPU tests (label gpu, tests/CMakeLists.txt) can fail: apply one one-line bug at a time to the source
of the CUDA build, rebuild, run the GPU tests the mutant must break, require each of them to fail (a test that did not
run, was skipped, timed out or passed does not count), restore the source. The tests must pass on the unmutated
source first, and the tests that killed a mutant must pass again on the restored source. Run it on the machine with
the GPU, in a CUDA build (-DCPPMPAS_ENABLE_CUDA=ON) whose CPU fixtures (initdump_*, dycore_*) the vs_cpu tests use.

usage: gpu_mutation_check.py <source dir> <build dir> [i,j,...]
The mutants: GPU-only bugs (the launch wrappers, kernel_fail, the stack limit, the skip path, device math, FMA
contraction, the CUDA flag policy) and mutants of tests/mutation_check.py, found by their fragment, for the GPU tests
of the dycore paths the GPU-only bugs do not single out (JW's Smagorinsky viscosity and 4th-order filters, the
restart run).
"""
import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("mutation_check", HERE / "mutation_check.py")
mc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mc)

B, BC, X, L = "src/core/backend.hpp", "src/core/backend_cuda.cu", "tools/cppmpas.cpp", "src/core/libm.hpp"
CM = "CMakeLists.txt"
AS, DP = "src/core_atmosphere/atm_advance_scalars.cpp", "src/core_atmosphere/atm_dissipation_perturbation.cpp"
MP, KS = "src/core_atmosphere/atm_microphysics.cpp", "src/physics/mp_kessler.hpp"
RAD, RDRV = "src/physics/module_ra_rrtmg.cpp", "src/physics/mpas_atmphys_radiation.cpp"
RG_RAD = ["gpu_radiation_RG_0", "gpu_radiation_RG_1800"]


def dev(orig, mut):
    """the mutated statement in the device code only (the CPU build keeps the original): the vs_cpu tests see it.
    The mutated statement must use the same variables as the original: an extended lambda's implicit captures are
    the host pass's, so a variable only the device branch names is not captured (a first version that divided by
    rho_zz_old in place of rho_zz_new, or dropped pressure_b, read another capture's bytes on the device). It must
    also name them in the original's order: the device pass lays out the captures in the order of their first use
    in its body, so a swap of two captures reads each from the other's slot and cancels (a first o3clim mutant)."""
    return f"#if defined(__CUDA_ARCH__)\n{mut}\n#else\n{orig}\n#endif"


def SC(steps, *fields):
    return [f"gpu_dycore_SC_step{s}_{f}" for s in steps for f in fields]


SCV = ["gpu_dycore_SC_vs_cpu", "gpu_dycore_SC_mpas_compare"]
MW10 = [f"gpu_dycore_MW_step{s}_{f}" for s in (1, 10) for f in ("u", "theta_m")] + ["gpu_dycore_MW_vs_cpu"]
JWSTEP = [f"gpu_dycore_JW_step{s}_{f}" for s in (1, 10) for f in ("u", "theta_m")]
JW10 = JWSTEP + ["gpu_dycore_JW_vs_cpu"]
# (file, original fragment, mutated fragment, GPU tests that must fail)
GPU_MUTATIONS = [
    # a kernel skips the last element of its range
    (B, "  if (i <= long(last)) k(int(i));", "  if (i < long(last)) k(int(i));", ["gpu_device", "gpu_backend"]),
    # a whole-array kernel skips the last element (the garbage element of an MPAS array: only gpu_backend sees it)
    (B, "  if (i < n) k(i);", "  if (i + 1 < n) k(i);", ["gpu_backend"]),
    # the one-thread kernel does nothing
    (B, "template <class K> __global__ void kserial(K k) { k(); }",
     "template <class K> __global__ void kserial(K k) { (void)k; }", ["gpu_backend"] + MW10),
    # every launch reports a kernel failure
    (BC, "  if (g_err && g_err->set) {", "  if (g_err) {", ["gpu_device", "gpu_backend"]),
    # no device: exit 0 instead of the skip status
    (X, "      return gpu::kNoDeviceExit;", "      return 0;", ["gpu_skip_without_device"]),
    # device math: CUDA's pow in place of the libmvec lane on the device only (the host keeps glibc's)
    (L, "  return ::cppwrf::glibc::mvec::pow(arg(x), arg(y));",
     "#if defined(__CUDA_ARCH__)\n  return ::pow(x, y);\n#else\n  return ::cppwrf::glibc::mvec::pow(arg(x), arg(y));\n#endif",
     ["gpu_libm", "gpu_initdump_MW_exner", "gpu_initdump_JW_exner"] + MW10),
    # FMA contraction in the device code: nvcc's default --fmad=true (the strict flag left out)
    (CM, "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false;--ftz=false;", "$<$<COMPILE_LANGUAGE:CUDA>:--ftz=false;",
     ["cmake_cuda_strict_flags_last"] + MW10 + JW10),
    # kernel_fail does not end the thread: the statements after it run
    (B, '  detail::record_kernel_error(head, true, value, tail);\n  end_thread();',
     '  detail::record_kernel_error(head, true, value, tail);', ["gpu_backend"]),
    # a launch before anything initialised the runtime has no kernel error slot
    (B, "template <class Kern> void reserve_once(Kern* kernel) {\n  gpu::ensure_ready();",
     "template <class Kern> void reserve_once(Kern* kernel) {", ["gpu_backend"]),
    # the stack limit set to a kernel's frame even when it is smaller (lowered)
    (BC, "  if (a.localSizeBytes <= limit) {  // the limit is never lowered", "  if (false) {", ["gpu_backend"]),
    # the Release CUDA flags overwritten (the user's CMAKE_CUDA_FLAGS_RELEASE and CMake's -DNDEBUG dropped): no refused
    # flag appears and the strict flags stay last, so cmake_cuda_strict_flags_last passes it (the 1.2 GPU proof);
    # unit_cmake_flag_vars refuses any write of a CMAKE_<LANG>_FLAGS variable in the project's CMake files, in every
    # build (tests/check_cmake_flag_vars.py; also mutant 1356 of tests/mutation_check.py, on the CPU CI). Since the
    # OPM127 review a CUDA configure refuses it too (cppmpas_check_fp_variables: the variable differs from its cache
    # entry), and cmake_cuda_strict_flags_last checks the cached Release flags: here it does not configure.
    (CM, "  enable_language(CUDA)\n", "  enable_language(CUDA)\n  set(CMAKE_CUDA_FLAGS_RELEASE \"-O3\")\n",
     ["unit_cmake_flag_vars"]),
    # host fast-math through -Xcompiler not refused
    (CM, "|-Ofast|-f(fast-math|unsafe-math-optimizations|", "|-Ofast|-f(unsafe-math-optimizations|",
     ["cmake_rejects_cuda_6_CMAKE_CUDA_FLAGS", "cmake_rejects_cuda_6_CMAKE_CUDA_FLAGS_RELEASE"]),
    # --- the supercell's kernels, each mutant in the device code only ---
    # device math: CUDA's exp in place of the libmvec exp lane (Kessler's saturation pressure)
    (L, "CPPMPAS_FORCEINLINE double mvec_exp(double x) { return ::cppwrf::glibc::mvec::exp(arg(x)); }",
     "CPPMPAS_FORCEINLINE double mvec_exp(double x) {\n" + dev("  return ::cppwrf::glibc::mvec::exp(arg(x));",
                                                             "  return ::exp(x);") + "\n}", ["gpu_libm"]),
    # scalar transport, rk_steps 1-2 (TI:4772-4776): the 3rd-order weight's upwind sign flipped
    (AS, "        sw2(k, j) = m.adv_coefs(j, iEdge) + sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);",
     dev("        sw2(k, j) = m.adv_coefs(j, iEdge) + sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);",
         "        sw2(k, j) = m.adv_coefs(j, iEdge) - sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);"),
     SC((1, 10), "qv") + SCV),
    # monotonic transport, rk_step 3 (TI:5731-5735): the vertical flux divergence with the wrong sign of one face
    # (the divisor is rho_lim since the split transport, TI:5725-5735)
    (AS, "            (scalar_new(k, iCell) + (-(rdnw(k) * (wdtn(k + 1, iCell) - wdtn(k, iCell))))) / rho_lim(k, iCell);",
     dev("            (scalar_new(k, iCell) + (-(rdnw(k) * (wdtn(k + 1, iCell) - wdtn(k, iCell))))) / rho_lim(k, iCell);",
         "            (scalar_new(k, iCell) + (-(rdnw(k) * (wdtn(k + 1, iCell) + wdtn(k, iCell))))) / rho_lim(k, iCell);"),
     SC((1, 10), "qv") + SCV),
    # the limiter's bounds (TI:5374-5392) over five of the six neighbours: only the 30-min state sees it
    (AS, "        for (int j = 1; j <= 6; ++j) {\n          mx = vmax",
     dev("        for (int j = 1; j <= 6; ++j) {", "        for (int j = 1; j <= 5; ++j) {") + "\n          mx = vmax",
     ["gpu_dycore_SC_restart_qv", "gpu_dycore_SC_output30_qv"]),
    # perturbation mixing of u (DM:859-862): u + u_init in place of u - u_init
    (DP, "      u_mix[k] = u(k, iEdge) - u_init(k) * cosa + v_init(k) * sina;",
     dev("      u_mix[k] = u(k, iEdge) - u_init(k) * cosa + v_init(k) * sina;",
         "      u_mix[k] = u(k, iEdge) + u_init(k) * cosa + v_init(k) * sina;"), SC((10,), "u") + SCV),
    # perturbation mixing of theta (DM:1460-1462): t_init of the wrong level
    (DP, "              (((theta_m(k + 1, iCell) - t_init(k + 1, iCell)) - (theta_m(k, iCell) - t_init(k, iCell))) / (zp - z0) -",
     dev("              (((theta_m(k + 1, iCell) - t_init(k + 1, iCell)) - (theta_m(k, iCell) - t_init(k, iCell))) / (zp - z0) -",
         "              (((theta_m(k + 1, iCell) - t_init(k, iCell)) - (theta_m(k, iCell) - t_init(k, iCell))) / (zp - z0) -"),
     SC((10,), "theta_m") + SCV),
    # microphysics_to_MPAS (PI:903-934): theta_m from qc in place of qv
    (MP, "      theta_m(k, i) = P(th_p, i, k) * (1.0 + rvord * P(qv_p, i, k));",
     dev("      theta_m(k, i) = P(th_p, i, k) * (1.0 + rvord * P(qv_p, i, k));",
         "      theta_m(k, i) = P(th_p, i, k) * (1.0 + rvord * P(qc_p, i, k));"), SC((1, 10), "theta_m") + SCV),
    # the Kessler kernel on the device without libmvec's 2-lane functions (scalar pow / exp for every column)
    (KS, "CPPMPAS_HD inline bool lane(int i, int n) { return n > 1 && !((n & 1) && i == n - 1); }",
     "CPPMPAS_HD inline bool lane(int i, int n) {\n" + dev("  return n > 1 && !((n & 1) && i == n - 1);", "  return false;")
     + "\n}", ["gpu_dycore_SC_restart_qc", "gpu_dycore_SC_restart_qr", "gpu_dycore_SC_output30_qc",
               "gpu_dycore_SC_output30_qr"]),
    # the surface pressure of PI:950-964 with the base-state pressure of level 2
    (MP, "    surface_pressure(i) = surface_pressure(i) + pressure_p(1, i) + pressure_b(1, i);",
     dev("    surface_pressure(i) = surface_pressure(i) + pressure_p(1, i) + pressure_b(1, i);",
         "    surface_pressure(i) = surface_pressure(i) + pressure_p(1, i) + pressure_b(2, i);"),
     ["gpu_dycore_SC_restart_surface_pressure", "gpu_dycore_SC_output30_surface_pressure"]),
    # --- the radiation step of RG on the device (tests/radiation_replay), each mutant in the device code only ---
    # o3climatology_from_MPAS (OZ:317-321): the second month subtracted. (A first version swapped fact1 and fact2: it
    # survived, a mutant of nothing: the device pass orders an extended lambda's implicit captures by their first use
    # in the body it compiles, the host pass by its own, so a swap of two captures in the device branch reads each
    # from the other's slot and cancels. The mutated statement must use the captures in the original's order.)
    (RDRV, "    for (int k = 1; k <= noz; ++k) o3clim(k, iCell) = fact1 * ozmixm(nm, k, iCell) + fact2 * ozmixm(np, k, iCell);",
     dev("    for (int k = 1; k <= noz; ++k) o3clim(k, iCell) = fact1 * ozmixm(nm, k, iCell) + fact2 * ozmixm(np, k, iCell);",
         "    for (int k = 1; k <= noz; ++k) o3clim(k, iCell) = fact1 * ozmixm(nm, k, iCell) - fact2 * ozmixm(np, k, iCell);"),
     RG_RAD),
    # calc_cldfraction (CL:361): the exponent gamma in place of pexp. RG's 00:00 call has no cloud water or ice
    # anywhere (qcld < qcldmin in every cell, cldfrac = 0): only the 00:30 call reaches this statement
    (RDRV, "        cldfrac_p(i, k) = libm::pow(rhum / rhgrid, pexp) * (1. - libm::exp(arg));  // CL:361",
     dev("        cldfrac_p(i, k) = libm::pow(rhum / rhgrid, pexp) * (1. - libm::exp(arg));  // CL:361",
         "        cldfrac_p(i, k) = libm::pow(rhum / rhgrid, gamma) * (1. - libm::exp(arg));  // CL:361"), ["gpu_radiation_RG_1800"]),
    # the LW o3vmr diagnostic (RL:489): the pressures in units of 10 Pa
    (RDRV, "        p2dv(i, k) = pres_hyd_p(i, k) / 100.;",
     dev("        p2dv(i, k) = pres_hyd_p(i, k) / 100.;", "        p2dv(i, k) = pres_hyd_p(i, k) / 10.;"), RG_RAD),
    # rrtmg_lwrad's standard profile above the model top (LW 11993) matched at level kte + 1. (A first version asked for
    # at least two buffer layers, LW 11822: equivalent on RG, whose top pressures, 7.5-12.4 hPa, give 2-3 everywhere.)
    (RAD, "    v.tz[K(k)] = w.varint[K(k)] + (v.tz[K(kte)] - w.varint[K(kte)]);",
     dev("    v.tz[K(k)] = w.varint[K(k)] + (v.tz[K(kte)] - w.varint[K(kte)]);",
         "    v.tz[K(k)] = w.varint[K(k)] + (v.tz[K(kte + 1)] - w.varint[K(kte + 1)]);"), RG_RAD),
    # the LW stage of the level sums skips the top level of every column
    (RAD, "      if (lev > nlay[c]) return;",
     dev("      if (lev > nlay[c]) return;", "      if (lev >= nlay[c]) return;"), RG_RAD),
    # the SW zenith angle (SW 10206) with CUDA's cos in place of glibc's
    (RAD, "  const real coszrs = sinlat * sindec + coslat * cosdec * libm::cos(hrang);",
     dev("  const real coszrs = sinlat * sindec + coslat * cosdec * libm::cos(hrang);",
         "  const real coszrs = sinlat * sindec + coslat * cosdec * ::cos(hrang);"), RG_RAD),
    # the SW McICA subcolumns (SW 10540-10549) with permuteseed 2 (no cloud at 00:00: the 00:30 call)
    (RAD, "  mcica_subcol(icld, 1, 112, nlay, v.pavel, v.cldfrac, w.hlay, in.idcor, in.julday, lat,",
     dev("  mcica_subcol(icld, 1, 112, nlay, v.pavel, v.cldfrac, w.hlay, in.idcor, in.julday, lat,",
         "  mcica_subcol(icld, 2, 112, nlay, v.pavel, v.cldfrac, w.hlay, in.idcor, in.julday, lat,"), ["gpu_radiation_RG_1800"]),
]
# tests/mutation_check.py mutants by a piece of their original fragment, with the GPU tests they must break (a mutant
# of the shared source changes the CPU build alike: the vs_cpu tests are not among them)
CPU_MUTANTS = [
    # JW: smagorinsky_2d's eddy viscosity from u twice instead of u and v
    ("smagorinsky_2d(m, f.eddy_visc_horz, f.u2, d.v,", JWSTEP),
    # JW: the del4 vorticity of u_dissipation_3d (DM:735-751)
    ("        const real edge_sign = m.invAreaTriangle(iVertex) * m.dcEdge(iEdge) * m.edgesOnVertex_sign(i, iVertex);",
     JWSTEP),
    # the RBF reconstruction coefficients and the local vertical unit vectors (init block, not in the initdump set)
    ("    alpha = alpha / static_cast<real>(pointCount);", ["gpu_init_restart_MW", "gpu_init_restart_JW"]),
    ("      mpas_unit_vec_in_r3(v);\n      for (int d = 1; d <= 3; ++d) lvu(d, iCell) = v[d - 1];",
     ["gpu_init_restart_JW"]),
    # the restart run: the coupled fields of the restart stream recomputed instead of kept (mpas_atm_core.F:522)
    ("  if (!cfg.config_do_restart || (cfg.config_do_restart && cfg.config_do_DAcycling)) atm_in",
     ["gpu_dycore_restart0_MW_rho_zz", "gpu_dycore_restart0_MW_exner", "gpu_dycore_restart0_MW_ru"]),
]


def cpu_mutant(piece):
    # piece: a piece of the original fragment, or (that piece, a piece of the mutated one) when two mutants share the
    # original (the restart stream's tslb and re_cloud mutants of mpas_reader.cpp)
    orig, mut = piece if isinstance(piece, tuple) else (piece, "")
    hits = [m for m in mc.MUTATIONS if orig in m[1] and mut in m[2]]
    if len(hits) != 1:
        raise SystemExit(f"tests/mutation_check.py: {len(hits)} mutants with the fragment {piece!r}")
    return hits[0][:3]


# --- the physics on the GPU (RG): each mutant in the device code only, appended after the indices above ---
PH, DG = "src/physics/", "src/core_atmosphere/diagnostics/"
RGR = lambda *f: [f"gpu_dycore_RG_restart_{x}" for x in f]
RGV = ["gpu_dycore_RG_vs_cpu"]
RGS = lambda f: [f"gpu_dycore_RG_streams_{f}"]
RG24 = lambda f: [f"gpu_dycore_RG24_{f}"]
PHYSICS_MUTATIONS = [
    # MPAS_to_physics' model-top pressure (PI:494-506) without the libmvec log / exp lanes
    (PH + "mpas_atmphys_interface.cpp", "      if (lane(i - its, n))",
     dev("      if (lane(i - its, n))", "      if (false && lane(i - its, n))"), RGR("theta_m", "hfx") + RGV),
    # sfclayer_from_MPAS (SL:422-470): twice the roughness length
    (PH + "mpas_atmphys_sfclayer.cpp", "    p.znt[I(i)] = m.znt(i);",
     dev("    p.znt[I(i)] = m.znt(i);", "    p.znt[I(i)] = 2. * m.znt(i);"), RGR("ust", "hfx") + RGV),
    # Noah's SFLX (ICE = 0 points) skipped
    (PH + "module_sf_noahdrv.cpp", "    nk(ii, 0);   // returns at once unless ICE = 0 on land (active)",
     dev("    nk(ii, 0);   // returns at once unless ICE = 0 on land (active)", "    (void)nk;"),
     RGR("skintemp", "tslb") + RGV),
    # the sea-ice driver's SFLX skipped
    (PH + "module_sf_noahdrv.cpp", "  parallel_for(a.its, a.ite, [=] CPPMPAS_LAMBDA(int i) { si(i - ims, 0); });",
     "  parallel_for(a.its, a.ite, [=] CPPMPAS_LAMBDA(int i) {\n" + dev("    si(i - ims, 0);", "    (void)si; (void)(i - ims);")
     + "\n  });", RGR("skintemp", "hfx")),
    # seaice_to_MPAS (seaice.F:387-405): open-water albedo 0.07
    (PH + "mpas_atmphys_driver_lsm.cpp", "      L.at(L.sfc_albedo_p, i) = x * L.at(L.sfc_albedo_p, i) + (1. - x) * 0.08;",
     dev("      L.at(L.sfc_albedo_p, i) = x * L.at(L.sfc_albedo_p, i) + (1. - x) * 0.08;",
         "      L.at(L.sfc_albedo_p, i) = x * L.at(L.sfc_albedo_p, i) + (1. - x) * 0.07;"), RGR("sfc_albedo")),
    # atmphys_sfc_diagnostics: th2m one kelvin off
    (PH + "mpas_atmphys_driver_lsm.cpp", "    p.th2m(i) = p.t2m(i) * libm::pow(pc::P0 / p.surface_pressure(i), pc::rcp);",
     dev("    p.th2m(i) = p.t2m(i) * libm::pow(pc::P0 / p.surface_pressure(i), pc::rcp);",
         "    p.th2m(i) = p.t2m(i) * libm::pow(pc::P0 / p.surface_pressure(i), pc::rcp) + 1.;"), RGR("th2m")),
    # YSU's column kernel skipped
    (PH + "mpas_atmphys_pbl.cpp", "    parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) { k(i - 1, 0); });",
     "    parallel_for(its, ite, [=] CPPMPAS_LAMBDA(int i) {\n" + dev("      k(i - 1, 0);", "      (void)k;") + "\n    });",
     RGR("rublten", "rthblten") + RGV),
    # GWDO's column routine skipped
    (PH + "mpas_atmphys_gwdo.cpp", "    bl_gwdo::bl_gwdo_run<real>(c, kte, gravity, cp, R_d, ep_1, pii, m.dt_pbl);",
     dev("    bl_gwdo::bl_gwdo_run<real>(c, kte, gravity, cp, R_d, ep_1, pii, m.dt_pbl);", "    (void)c; (void)kte; (void)m.dt_pbl;"),
     RGR("dtaux3d", "dusfcg")),
    # New Tiedtke's cuinin without the libmvec lanes
    (PH + "module_cu_ntiedtke.cpp", "    c.cuinin_mvec = lane(i - its, im);",
     dev("    c.cuinin_mvec = lane(i - its, im);", "    c.cuinin_mvec = false && lane(i - its, im);"),
     RGR("rthcuten", "rqvcuten")),
    # CV:843-849: the forcing's temperature tendency without the exner factor
    (PH + "mpas_atmphys_convection.cpp",
     "          (m.rthdynten(k, i) + m.rthblten(k, i) + m.rthratenlw(k, i) + m.rthratensw(k, i)) * v.pi_p(i, k);",
     dev("          (m.rthdynten(k, i) + m.rthblten(k, i) + m.rthratenlw(k, i) + m.rthratensw(k, i)) * v.pi_p(i, k);",
         "          (m.rthdynten(k, i) + m.rthblten(k, i) + m.rthratenlw(k, i) + m.rthratensw(k, i)) * (0. * v.pi_p(i, k) + 1.);"),
     RGR("rthcuten", "rqvcuten")),
    # WSM6 without the libmvec lanes of the warm-rain loop (every column the scalar log / exp)
    (PH + "module_mp_wsm6.cpp", "           sr, i - its, ite - its + 1);",
     dev("           sr, i - its, ite - its + 1);", "           sr, 0 * (i - its), 1 + 0 * (ite - its + 1));"),
     RGR("qr", "qv") + RGV),
    # compute_radar_reflectivity skipped (l_diags)
    (PH + "mpas_atmphys_microphysics.cpp",
     "      wsm6::refl10cm_wsm6(*m.radar, qv1d, qr1d, qs1d, qg1d, t1d, p1d, dBZ1d, kte);",
     dev("      wsm6::refl10cm_wsm6(*m.radar, qv1d, qr1d, qs1d, qg1d, t1d, p1d, dBZ1d, kte);", "      (void)m.radar;"),
     RG24("diag.2026-10-12_03.00.00")),
    # compute_relhum (DRV:798-850) in tenths
    (PH + "mpas_atmphys_microphysics.cpp", "        m.relhum(k, i) = m.relhum(k, i) * 100.;",
     dev("        m.relhum(k, i) = m.relhum(k, i) * 100.;", "        m.relhum(k, i) = m.relhum(k, i) * 10.;"),
     RGS("history.2026-10-12_01.00.00")),
    # physics_get_tend (TD:382-426): the PBL's edge tendency subtracted
    (PH + "mpas_atmphys_todynamics.cpp",
     "      for (int k = 1; k <= nV; ++k) tend_u(k, i) = tend_u(k, i) + m.rublten_Edge(k, i) * mass_edge(k, i);",
     dev("      for (int k = 1; k <= nV; ++k) tend_u(k, i) = tend_u(k, i) + m.rublten_Edge(k, i) * mass_edge(k, i);",
         "      for (int k = 1; k <= nV; ++k) tend_u(k, i) = tend_u(k, i) - m.rublten_Edge(k, i) * mass_edge(k, i);"),
     ["gpu_dycore_RG_step1_u"] + RGV),
    # TI:2777-2783: rthdynten without the qv term
    (PH + "mpas_atmphys_driver.cpp",
     "      rthdynten(k, iCell) = fac_m * (rthdynten(k, iCell) - theta_local * rv / rgas * rqvdynten(k, iCell));",
     dev("      rthdynten(k, iCell) = fac_m * (rthdynten(k, iCell) - theta_local * rv / rgas * rqvdynten(k, iCell));",
         "      rthdynten(k, iCell) = fac_m * (rthdynten(k, iCell) + 0. * theta_local * rv / rgas * rqvdynten(k, iCell));"),
     RGR("rthdynten")),
    # interp_tofixed_pressure: the trapping level one too high
    (DG + "mpas_isobaric_diagnostics.cpp", "          kupper[icol] = kk;",
     dev("          kupper[icol] = kk;", "          kupper[icol] = kk > 1 ? kk - 1 : kk;"),
     RGS("diag.2026-10-12_00.00.00")),
    # the updraft helicity's vertex-to-cell sums without the kite areas
    (DG + "mpas_convective_diagnostics.cpp",
     "            updraft_helicity(k, iCell) = updraft_helicity(k, iCell) + kiteAreasOnVertex(j, i) * vorticity(k, i);",
     dev("            updraft_helicity(k, iCell) = updraft_helicity(k, iCell) + kiteAreasOnVertex(j, i) * vorticity(k, i);",
         "            updraft_helicity(k, iCell) = updraft_helicity(k, iCell) + 0. * kiteAreasOnVertex(j, i) * vorticity(k, i);"),
     RG24("diag.2026-10-12_03.00.00")),
    # getcape skipped
    (DG + "mpas_convective_diagnostics.cpp",
     "      getcape(nVertLevels, p_in.data(), t_in.data(), td_in.data(), cape_out, cin_out);",
     dev("      getcape(nVertLevels, p_in.data(), t_in.data(), td_in.data(), cape_out, cin_out);", "      (void)p_in;"),
     RGS("diag.2026-10-12_00.00.00")),
    # KernelCopy in the CUDA build copies zero tables in place of the scheme's (the CPU build reads the tables directly):
    # the GPU run itself fails (its step and restart checks are then Not Run, which counts for nothing)
    (PH + "mpas_atmphys_interface.hpp", "  void set(const T& x) { s.assign(1, x); }", "  void set(const T& x) { (void)x; s.assign(1, T{}); }",
     ["gpu_dycore_run_RG"]),
]


# --- the GPU audit's situations (tests/test_hardening.cpp, test_gpu_mvec_log.cu, hardening_columns.py, the chunked
# radiation replay, the rdc refusal), each mutant in the device code only where the CPU build must stay right ---
OFF3 = "    return std::ptrdiff_t(i) + std::ptrdiff_t(j) * sj + std::ptrdiff_t(k) * sk;"
SFCG = "  if (!(s > static_cast<T>(-1.0) && s < static_cast<T>(2147483647.0)))"
SWCOL = "      rrtmg_swrad_column(a, albedo, xlong, xtime, gmt, radt, degrad, declin, out, its + c0 + ci,"
KP = '      if (kp >= kte) kernel_fail("refl10cm_1km: no level midpoint at or above 1 km AGL (MPAS reads zp(kte+1))");'
HARDENING_MUTATIONS = [
    # the libmvec log lanes' scalar fallback on the device: CUDA's log / log10 (no CPPWRF_GLIBC_MATH there)
    (L, "#ifndef CPPWRF_GLIBC_MATH\n#define CPPWRF_GLIBC_MATH 1\n#endif",
     "#if !defined(CPPWRF_GLIBC_MATH) && !defined(__CUDA_ARCH__)\n#define CPPWRF_GLIBC_MATH 1\n#endif", ["gpu_mvec_log"]),
    # New Tiedtke's MIN on the device as the C++ conditional: nvcc makes it min.f64 (-0.0 below +0.0)
    ("src/physics/cu_ntiedtke.hpp", "CPPMPAS_HD inline T sel_lt(T a, T b) {\n#if defined(__CUDA_ARCH__)",
     "CPPMPAS_HD inline T sel_lt(T a, T b) {\n#if 0", ["gpu_hardening_ntclamp"]),
    # the surface layer's table index unchecked on the device
    ("src/physics/sf_sfclayrev.hpp", SFCG, dev(SFCG, "  if (false)"), ["gpu_hardening_sfclayrev"]),
    # YSU's offsets in int on the device
    ("src/physics/bl_ysu.hpp", OFF3, dev(OFF3, "    return i + j * sj + k * sk;"), ["gpu_hardening_views"]),
    # refl10cm_1km past the column on the device
    (PH + "mpas_atmphys_microphysics.cpp", KP, dev(KP, KP.replace("if (kp >= kte)", "if (false && kp >= kte)")),
     ["gpu_hardening_wsm6_1km"]),
    # the SW chunk's columns from 0 in every chunk (a chunk of 4096 columns, RG's one, hides it)
    (PH + "module_ra_rrtmg.cpp", SWCOL, dev(SWCOL, SWCOL.replace("its + c0 + ci,", "its + c0 * 0 + ci,")),
     ["gpu_radiation_RG_0_chunk7", "gpu_radiation_RG_1800_chunk7"]),
    # a CUDA source without -rdc=true accepted
    (B, "#if defined(__CUDACC__) && !defined(__HIP__) && !defined(__CUDACC_RDC__)", "#if 0", ["cmake_cuda_requires_rdc"]),
]


# the restart runs on the GPU (RGR, RGR24): tests/mutation_check.py mutants of the restart stream's physics fields
# and physics_init's restart branches, which reach the device through managed memory (appended after the above)
RGRG = ["gpu_dycore_RGR_restart_all", "gpu_dycore_RGR_restart_restart.2026-10-12_02.10.00"]
RESTART_MUTANTS = [
    # read_restart_pools skips tslb (the RG run reads it with the input stream)
    (('    return std::find(done.begin(), done.end(), n) != done.end() ||', 'n == "tslb"'),
     RGRG + ["gpu_dycore_RGR24_restart_all"]),
    # lsminit's cold-start part on a restart
    ("  if (!cfg.config_do_restart) {                                            // :124", RGRG),
]


# the convection_permitting kernels (the column work buffer) and the device selections (core/minmax.hpp)
CP_GPU_MUTATIONS = [
    # sel_lt on the device as the C++ conditional: nvcc makes it min.f64 (-0.0 below +0.0) in every helper built on it
    ("src/core/minmax.hpp", "CPPMPAS_HD inline T sel_lt(T a, T b) {\n#if defined(__CUDA_ARCH__)",
     "CPPMPAS_HD inline T sel_lt(T a, T b) {\n#if 0", ["gpu_minmax", "gpu_no_fp_minmax"]),
    # every column of a column kernel on the same bytes of the work buffer (MYNN, Thompson, Grell-Freitas, New
    # Tiedtke: the CPU build has no buffer). The mutated run stops, so the tests of its output are "Not Run", which
    # is no kill: the run test itself is the kill
    ("src/core/column_work.hpp", "      p_ = w.base + std::size_t(i - w.first) * w.bpc;", "      p_ = w.base;",
     ["gpu_dycore_run_RGCP"]),
    # the chunked column launches leave out a last chunk smaller than the others (RGCP with CPPMPAS_COLUMN_CHUNK=1000:
    # its columns 10001-10242)
    ("src/core/column_work.hpp", "  for (long c0 = first; c0 <= long(last); c0 += long(cols)) {",
     "  for (long c0 = first; c0 + long(cols) - 1 <= long(last); c0 += long(cols)) {", ["gpu_dycore_RGCP_chunk1000"]),
    # Noah-MP's column (its NoahmpType in the work buffer) given 8 bytes too few: the device's take() refuses it
    # (kernel_fail); the CPU build has no buffer
    ("src/physics/mpas_atmphys_driver_lsm_noahmp.cpp",
     "constexpr std::size_t kNoahmpColumnBytes = column_bytes<nm::NoahmpType>(1);",
     "constexpr std::size_t kNoahmpColumnBytes = column_bytes<nm::NoahmpType>(1) - 8;", ["gpu_dycore_run_RGNMP"]),
    # cal_cldfra3's column given 10 of its 11 level arrays in the work buffer: the device's take() refuses it
    ("src/physics/mpas_atmphys_radiation.cpp", "    constexpr std::size_t kBytes = column_bytes<real>(cldfra3::kColumnLevels) * 11;",
     "    constexpr std::size_t kBytes = column_bytes<real>(cldfra3::kColumnLevels) * 10;", ["gpu_dycore_run_RGCFT"]),
    # the Tiedtke column given half of its kernel's arrays in the work buffer: the device's take() refuses the
    # column (kernel_fail); the CPU build has no buffer
    ("src/physics/module_cu_tiedtke.cpp", "                                 td::kWorkBytes<real>;",
     "                                 td::kWorkBytes<real> / 2;", ["gpu_dycore_run_RGTDK"]),
]


# the launch, the asynchronous regions and the managed cache of the performance work (core/backend.hpp,
# core/backend_cuda.cu, core/field.hpp), each killed by gpu_backend's checks 9-11
F = "src/core/field.hpp"
PERF_GPU_MUTATIONS = [
    # parallel_for_levels leaves out the last level of the last element
    (B, "  if (t >= nelem * long(nk)) return;", "  if (t + 1 >= nelem * long(nk)) return;", ["gpu_backend"]),
    # an AsyncRegion's end waits but drops the kernel_fail of its launches
    (BC, "  if (--g_async_depth == 0) synchronize(what_);", "  if (--g_async_depth == 0) (void)cudaDeviceSynchronize();",
     ["gpu_backend"]),
    # the fill kernel writes value-initialised elements instead of the fill value
    (F, "  if (i < n) p[i] = v;", "  if (i < n) p[i] = T{};", ["gpu_backend"]),
    # value-initialisation does not zero the block (a reused block keeps what it held)
    (BC, '  ck(cudaMemset(p, 0, bytes), "cudaMemset");', "  (void)p;", ["gpu_backend"]),
    # a block given back twice to the cache: two live vectors share it
    (BC, "    P.free[c].push_back(p);", "    P.free[c].push_back(p);\n    P.free[c].push_back(p);", ["gpu_backend"]),
    # interleaved column work arrays: every column on the slots of the first (Thompson's layout, gpu_backend check 12;
    # the RGCP run stops in sf_mynn's psih_unstable table check, so its comparisons do not run)
    ("src/core/column_work.hpp", "      p_ = w.base + std::size_t(i - w.first) * 8;", "      p_ = w.base;",
     ["gpu_backend", "gpu_dycore_run_RGCP"]),
    # Kain-Fritsch's interleaved column (cu_kf.hpp CPPMPAS_KF_ARRAY) given one row too few: the device's take_levels
    # refuses its last array (kernel_fail); the CPU build has no buffer
    ("src/physics/cu_kf.hpp",
     "inline constexpr std::size_t kColumnRows = 0 CPPMPAS_KF_COLUMN_IN(CPPMPAS_KF_ROWS) CPPMPAS_KF_COLUMN(CPPMPAS_KF_ROWS);",
     "inline constexpr std::size_t kColumnRows = 0 CPPMPAS_KF_COLUMN_IN(CPPMPAS_KF_ROWS) CPPMPAS_KF_COLUMN(CPPMPAS_KF_ROWS) - 1;",
     ["gpu_dycore_run_RGKF"]),
]

# the host reads inside the AsyncRegions and the managed cache's blocks given back in one
ASYNC_GPU_MUTATIONS = [
    # rrtmg_lwrad reads the layers of each column without waiting for the kernel that counts them: the delayed run
    # sizes the buffers by what the block held before (an illegal memory access in the stages)
    (RAD, '  gpu::synchronize("rrtmg_lwrad layers");\n', "", ["gpu_dycore_RG_async_delay"]),
    # a vector filled on the host in an AsyncRegion may get a block given back in it (gpu_backend check 13)
    (BC, "  for (auto* m : {device_init ? &P.recent : nullptr, &P.free}) {", "  for (auto* m : {&P.recent, &P.free}) {",
     ["gpu_backend"]),
]

# the remaining host accesses in the AsyncRegions, the stream-ordered zeroing, the regions on a device without
# concurrent managed access and the timers' wait at a region's end
LSM, TM = "src/physics/mpas_atmphys_driver_lsm.cpp", "src/core/timers.cpp"
ASYNC2_GPU_MUTATIONS = [
    # Noah's soil thicknesses read on the host from dzs_p, which lsm_from_MPAS's queued kernel writes: the delayed run
    # gives SFLX the block's earlier bytes as SLDPTH
    (LSM, "  a.dzs = &p.dzs(1, its); a.isurban = v.isurban; a.isice = p.isice;",
     "  a.dzs = L.dzs_p.data(); a.isurban = v.isurban; a.isice = p.isice;", ["gpu_dycore_RG_async_delay"]),
    # value-initialisation by cudaMemset, which on the A100 returns only after the device ran the queued launches
    # (gpu_backend check 14: the host waited for the region's kernel)
    (BC, '  ck(cudaMemsetAsync(p, 0, bytes, 0), "cudaMemsetAsync");', '  ck(cudaMemset(p, 0, bytes), "cudaMemset");',
     ["gpu_backend"]),
    # the radiation dump reads the longwave outputs without waiting for their launches
    (RDRV, '    gpu::synchronize("write_radiation_dump");\n', "", ["gpu_radiation_dump_RG_async_delay"]),
    # an AsyncRegion opened exactly on the devices without concurrent managed access (check 15 on one with it)
    (BC, "  if (!g_concurrent_managed) return;", "  if (g_concurrent_managed) return;", ["gpu_backend"]),
    # the timers' wait at a region's end takes a kernel_fail's Error and drops it (check 16)
    (TM, "  gpu::wait_idle();", '  try { gpu::synchronize("timers"); } catch (...) {}', ["gpu_backend"]),
    # value-initialisation does not zero the block (PERF_GPU_MUTATIONS' memset mutant on the stream-ordered memset)
    (BC, '  ck(cudaMemsetAsync(p, 0, bytes, 0), "cudaMemsetAsync");', "  (void)p;", ["gpu_backend"]),
]

# mp_thompson_aerosols (RGTHA): the Thompson column given 149 rows per level (the driver's 18 and mp_thompson's 131
# double arrays), fewer than its path takes with the aerosol arrays (18 + 131 + 5 bool rows; without the 12 aerosol
# arrays the path would fit): the device's take_levels refuses the column (kernel_fail); the CPU build has no buffer
THA_GPU_MUTATIONS = [
    ("src/physics/mp_thompson.hpp", "std::size_t(kMaxLevels + 2) * (18 + 10 + 131 + 22 + 5 + 3);",
     "std::size_t(kMaxLevels + 2) * (18 + 131);", ["gpu_dycore_run_RGTHA"]),
]


# the CAM radiation on the device (physics/mpas_atmphys_radiation_cam.cpp CamColumnKernel, physics/cam): the column
# blocks in the column work buffer, the managed abstot of every column, glibc's exp on the device
CAMD, CAML = "src/physics/mpas_atmphys_radiation_cam.cpp", "src/physics/cam/cam_lw_detail.hpp"
CAM_GPU = ["gpu_cam_column", "gpu_dycore_RGCAM_vs_cpu"]
CAM_GPU_MUTATIONS = [
    # every column of a launch in the first column's block of the work buffer (the threads overwrite one another)
    (CAMD, "    K(i, w.base + std::size_t(i - w.first) * w.bpc, w.bpc);", "    K(i, w.base, w.bpc);", CAM_GPU),
    # every column's stored absorptivities on the first column's slice of the managed abstot (read back at the steps
    # without doabsems)
    (CAMD, "    col.abstot = cam::A2{abstot + nabs * (ii - 1), 1, pverp, 1};",
     dev("    col.abstot = cam::A2{abstot + nabs * (ii - 1), 1, pverp, 1};",
         "    col.abstot = cam::A2{abstot + nabs * 0, 1, pverp, 1};"), CAM_GPU),
    # CUDA's exp in place of glibc's (__exp_fma) in the scalar column of the vectorised loops (the odd column counts of
    # gpu_cam_column; RG's 10242 columns are all in libmvec pairs)
    (CAML, "CPPMPAS_HD inline double vexp(bool lv, double x) { return lv ? libm::mvec_exp(x) : libm::exp(x); }",
     dev("CPPMPAS_HD inline double vexp(bool lv, double x) { return lv ? libm::mvec_exp(x) : libm::exp(x); }",
         "CPPMPAS_HD inline double vexp(bool lv, double x) { return lv ? libm::mvec_exp(x) : ::exp(x); }"),
     ["gpu_cam_column"]),
]


# several ranks on the GPU (core/halo.cpp: the pack kernels' buffer read by the host, the buffer the host fills for
# the unpack kernels; cppmpas_mpi_gpu, tests/mpi_gpu.cmake's delayed runs)
HALO = "src/core/halo.cpp"
MPI_DELAY = ["mpi_gpu_dycore_MWP2_async_delay", "mpi_gpu_dycore_RGP4_async_delay"]
MPI_GPU_MUTATIONS = [
    # the host copies the pack buffer into the messages without waiting for the pack kernels queued in atm_srk3's
    # AsyncRegion: the delayed run sends the buffer's bytes from before the kernels
    (HALO, '  gpu::synchronize("halo_exchange");\n', "", MPI_DELAY),
    # the receive buffer value-initialised on the device (a memset queued behind the delay) and then filled by the host:
    # the queued memset zeroes the received values before the unpack kernels read them
    (HALO, "  const FStorage<real> rbuf(flat.begin(), flat.end());",
     "  FStorage<real> rbuf(flat.size());\n  std::copy(flat.begin(), flat.end(), rbuf.begin());", MPI_DELAY),
]

# several ranks on one GPU and the column budget (core/gpu_budget.hpp, core/column_work.hpp column_store_for, the
# reports of tests/column_budget.cmake): the device's rank count, the budget of the device buffer, the dispatch of the
# kernels with large frames to the buffer storage (with their local arrays the stack reservation passes 16384 bytes
# per thread); then the GPU mutants whose call lines the buffer storage changed (the same bugs on the new lines)
BUDGET = ["mpi_gpu_dycore_RGP4_budget", "gpu_dycore_RG_budget"]
SHARED = ["mpi_gpu_dycore_RGP4_report"]
WSM6D, GWDOD = "src/physics/module_mp_wsm6.cpp", "src/physics/mpas_atmphys_gwdo.cpp"
BUDGET_GPU_MUTATIONS = [
    # one rank counted on the device: no buffer storage, the local arrays' frames reserved, no report
    (BC, "  g_ranks = ranks_on_device(par::comm().local_size(), n, dev);", "  g_ranks = 1;", SHARED),
    # the device's column work buffer sized without the budget: one launch per call, a buffer past the budget
    (BC, "    forced = column_budget_bytes();\n    if (g_ranks > 1) share", "    forced = 0;\n    if (g_ranks > 1) share",
     BUDGET),
    # WSM6 with its local arrays on a shared device (49216 bytes per thread)
    (WSM6D, "  if (column_store_in_buffer())\n    wsm6_columns<true>", "  if (false)\n    wsm6_columns<true>", SHARED),
    # the scalar transport with its local arrays on a shared device
    (AS, "      atm_advance_scalars_work<kMaxScalars, true>(", "      atm_advance_scalars_work<kMaxScalars, false>(",
     SHARED),
    # YSU with its local arrays on a shared device
    (PH + "mpas_atmphys_pbl.cpp", "    if (column_store_in_buffer())\n      column_store_for<true>(its, ite, ysu::",
     "    if (false)\n      column_store_for<true>(its, ite, ysu::", SHARED),
    # the convective diagnostics with their local arrays under the budget (the forecast's diagnostics at 00:00)
    ("src/core_atmosphere/diagnostics/mpas_convective_diagnostics.cpp",
     "  if (column_store_in_buffer())\n    convective_diagnostics_compute_columns<true>(c);",
     "  if (false)\n    convective_diagnostics_compute_columns<true>(c);", ["gpu_dycore_RG_budget"]),
    # GPU mutants 40, 43, 44, 50 on the calls of the buffer storage
    (GWDOD, "    bl_gwdo::bl_gwdo_run<real, InBuffer>(c, kte, gravity, cp, R_d, ep_1, pii, m.dt_pbl, cppmpas_cw_);",
     dev("    bl_gwdo::bl_gwdo_run<real, InBuffer>(c, kte, gravity, cp, R_d, ep_1, pii, m.dt_pbl, cppmpas_cw_);",
         "    (void)c; (void)kte; (void)m.dt_pbl;"), ["gpu_dycore_RG_restart_dtaux3d", "gpu_dycore_RG_restart_dusfcg"]),
    (WSM6D, "        i - its, ite - its + 1, cppmpas_cw_);",
     dev("        i - its, ite - its + 1, cppmpas_cw_);", "        0 * (i - its), 1 + 0 * (ite - its + 1), cppmpas_cw_);"),
     ["gpu_dycore_RG_restart_qr", "gpu_dycore_RG_restart_qv", "gpu_dycore_RG_vs_cpu"]),
    (PH + "mpas_atmphys_microphysics.cpp",
     "      wsm6::refl10cm_wsm6<InBuffer>(*m.radar, qv1d, qr1d, qs1d, qg1d, t1d, p1d, dBZ1d, kte, cppmpas_cw_);",
     dev("      wsm6::refl10cm_wsm6<InBuffer>(*m.radar, qv1d, qr1d, qs1d, qg1d, t1d, p1d, dBZ1d, kte, cppmpas_cw_);",
         "      (void)m.radar;"), ["gpu_dycore_RG24_diag.2026-10-12_03.00.00"]),
    ("src/core_atmosphere/diagnostics/mpas_convective_diagnostics.cpp",
     "      getcape<InBuffer>(nVertLevels, p_in.data(), t_in.data(), td_in.data(), cape_out, cin_out, cppmpas_cw_);",
     dev("      getcape<InBuffer>(nVertLevels, p_in.data(), t_in.data(), td_in.data(), cape_out, cin_out, cppmpas_cw_);",
         "      (void)p_in;"), ["gpu_dycore_RG_streams_diag.2026-10-12_00.00.00"]),
]

# FP32 on CUDA (cppmpas_fp32_gpu, tests/fp32.cmake): the device's float libm dispatch (core/libm.hpp) and its float
# selections (core/minmax.hpp). Build with GPU_MUT_TARGETS="cppmpas_fp32_cli cppmpas_fp32_gpu test_gpu_libm_fp32".
MM = "src/core/minmax.hpp"
FP32_GPU_MUTATIONS = [
    # CUDA's expf in place of glibc's (__expf_fma) on the device only: its result differs, and its PTX has ex2.approx
    (L, "CPPMPAS_FORCEINLINE float exp(float x) { return ::cppwrf::glibcf::expf(arg(x)); }",
     dev("CPPMPAS_FORCEINLINE float exp(float x) { return ::cppwrf::glibcf::expf(arg(x)); }",
         "CPPMPAS_FORCEINLINE float exp(float x) { return ::expf(x); }"), ["gpu_libm_fp32", "gpu_no_approx_fp32"]),
    # the device's 4-lane powf lane is the scalar powf (the dycore's exner of atm_compute_dyn_tend / init)
    (L, "  return ::cppwrf::mvec4::powf(arg(x), arg(y));",
     dev("  return ::cppwrf::mvec4::powf(arg(x), arg(y));", "  return ::cppwrf::glibcf::powf(arg(x), arg(y));"),
     ["gpu_libm_fp32", "gpu_dycore_fp32_MW_vs_cpu", "gpu_dycore_fp32_MW_mpas_compare"]),
    # the float a < b ? a : b as C++ on the device: nvcc makes min.f32 of it (FMNMX in the SASS)
    (MM, "    return detail::sel_f32<true>(a, b);", "    return a < b ? a : b;", ["gpu_no_fp_minmax_fp32"]),
    # the GPU twins of the real-data cases (tests/fp32.cmake fp32_add_test): the revised MM5 surface layer's 4-lane
    # rule scalar on the device only, so RG's steps differ from MPAS single and from the CPU FP32 run
    ("src/physics/sf_sfclayrev.hpp", "CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }",
     dev("CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }",
         "CPPMPAS_HD inline bool lane(int i, int n) { return false; }"),
     ["gpu_fp32_dycore_RG_mpas_compare", "gpu_fp32_dycore_RG_vs_cpu"]),
    # the float comparisons of the clamps (CPPMPAS_LT32 / GT32 / LE32 / GE32) as the C++ operator on the device:
    # ptxas for sm_120 folds the clamps into FMNMX again (389 in f9646d6's FP32 build). sm_120 builds only: sm_75
    # keeps them
    (MM, "    return cmp_f32<op>(a, b);", "    return op == 0 ? a < b : op == 1 ? a > b : op == 2 ? a <= b : a >= b;",
     ["gpu_no_fp_minmax_fp32"]),
]


# The device-visibility check of the CAM column kernel's arrays (mpas_atmphys_radiation_cam.cpp check_device_arrays,
# core/backend_cuda.cu device_visible): the FP32 RGCAM run and gpu_backend. Appended last, so the numbers of the
# mutants above stay.
CAM_VISIBLE_GPU_MUTATIONS = [
    # FP32: the kernel's r8 pin in host memory again (the std::vector of f9646d6, whose read in radozn faulted on the
    # GPU): camrad's device-visibility check (check_device_arrays) refuses the launch
    (CAMD, "  K.pin8 = cam.pin8.data();",
     "  static std::vector<double> host_pin8;\n  host_pin8.assign(cam.pin8.begin(), cam.pin8.end());\n"
     "  K.pin8 = host_pin8.data();", ["gpu_fp32_dycore_run_RGCAM"]),
    # the device-visibility check passes host memory (core/backend_cuda.cu device_visible)
    (BC, "  return a.type == cudaMemoryTypeManaged || a.type == cudaMemoryTypeDevice;", "  return true;",
     ["gpu_backend"]),
]


# The refusals of the accepted-path review of 1.1.0 that the GPU build adds or runs on the device: RGCPTHAG refused in
# the GPU build (tools/cppmpas.cpp, gpu_err_RGCPTHAG), sf_mynn's z/L conversion and topdown_cloudrad's level bounds
# in device code (gpu_hardening_sfmynn / mynntd: CUDA's cvt.rzi saturates where x86 gives -2^31). Appended last
REFUSAL_GPU_MUTATIONS = [
    ("tools/cppmpas.cpp", "      if (kGpuBuild && pr.cfg.config_physics_suite == \"convection_permitting\")\n",
     "      if (false)\n", ["gpu_err_RGCPTHAG"]),
    ("src/physics/sf_mynn.hpp", "  if (!(s > real(-2147483648.) && s < real(2147483647.)))\n", "  if (false)\n",
     ["gpu_hardening_sfmynn"]),
    ("src/physics/bl_mynn.hpp", "  if (kpbl + 3 > kte) kernel_fail(", "  if (false) kernel_fail(", ["gpu_hardening_mynntd"]),
]


# FP32 on several ranks on the GPU (tests/fp32_mpi.cmake), the review of cb9f792: 4 ranks sharing the device (the float
# InBuffer instantiations), the device budget, the delayed halo exchange, cppmpas_fp32_mpi_gpu's host libm imports,
# and mpas_to_physics' ni_p tail selection through sel_gt (the plain conditional on the device: FMNMX where ptxas folds
# it, sm_120; sm_75 / sm_80 keep the setp + selp, so there it is not killed; on sm_120 it survived too: mutant 112,
# EQUIVALENT, see the end of this file). Build with GPU_MUT_TARGETS="cppmpas_fp32_cli
# cppmpas_fp32_gpu cppmpas_fp32_mpi cppmpas_fp32_mpi_gpu"
FP32_MPI_DELAY = ["gpu_fp32_mpi_dycore_MWP2_async_delay", "gpu_fp32_mpi_dycore_RGP4_async_delay"]
FP32_MPI_GPU_MUTATIONS = [
    (BC, "  g_ranks = ranks_on_device(par::comm().local_size(), n, dev);", "  g_ranks = 1;",
     ["gpu_fp32_mpi_dycore_RGP4_report"]),
    (BC, "    forced = column_budget_bytes();\n    if (g_ranks > 1) share", "    forced = 0;\n    if (g_ranks > 1) share",
     ["gpu_fp32_mpi_dycore_RGP4_budget", "gpu_fp32_dycore_RG_budget"]),
    (HALO, '  gpu::synchronize("halo_exchange");\n', "", FP32_MPI_DELAY),
    (CM, "      add_executable(cppmpas_fp32_mpi_gpu ${_cli_cu} $<TARGET_OBJECTS:cppmpas_par_mpi> src/core/glibc_mathf_host.cpp)",
     "      add_executable(cppmpas_fp32_mpi_gpu ${_cli_cu} $<TARGET_OBJECTS:cppmpas_par_mpi>)", ["gpu_host_libm_fp32_mpi"]),
    ("src/physics/mpas_atmphys_interface.cpp",
     "CPPMPAS_HD inline real fmax0_src(real x) { return sel_gt(real(0.0), x); }",
     dev("CPPMPAS_HD inline real fmax0_src(real x) { return sel_gt(real(0.0), x); }",
         "CPPMPAS_HD inline real fmax0_src(real x) { return real(0.0) > x ? real(0.0) : x; }"),
     ["gpu_no_fp_minmax_fp32"]),
]


# 1.2.1: YSU's top-down mixing refuses on the device where MPAS reads outside its column (bl_ysu.hpp, kernel_fail in
# YSUKernel: hpbl from za(i,0), bl_ysu.F90:765; entrainment from level kte+1, bl_ysu.F90:851-852; gpu_hardening_ysutop
# records both on the device), each refusal dropped in the device code only; and the GPU build's restart with
# mp_thompson_aerosols and convection_permitting from a checkpoint of a GOCART cold start (tools/cppmpas.cpp run,
# aerosol_emission_profile_ratio; a branch only the GPU build takes in FP64: gpu_err_RGCPTHAG_restart). Appended last
YSU = "src/physics/bl_ysu.hpp"
PRO17_GPU_MUTATIONS = [
    (YSU, "      if (kpbl <= 0)\n        kernel_fail(\"bl_ysu: the top-down mixing's PBL top below the first level",
     dev("      if (kpbl <= 0)", "      if (false)") +
     "\n        kernel_fail(\"bl_ysu: the top-down mixing's PBL top below the first level", ["gpu_hardening_ysutop"]),
    (YSU, "          if (k + 2 >= nz)\n            kernel_fail(",
     dev("          if (k + 2 >= nz)", "          if (false)") + "\n            kernel_fail(", ["gpu_hardening_ysutop"]),
    ("tools/cppmpas.cpp", "(fp32_one_rank || (kGpuBuild && pr.cfg.config_physics_suite == \"convection_permitting\"))",
     "(fp32_one_rank || (false && pr.cfg.config_physics_suite == \"convection_permitting\"))",
     ["gpu_err_RGCPTHAG_restart"]),
]


def mutants():
    ms = ([m for m in GPU_MUTATIONS] + [cpu_mutant(p) + (t,) for p, t in CPU_MUTANTS] + PHYSICS_MUTATIONS +
          HARDENING_MUTATIONS + [cpu_mutant(p) + (t,) for p, t in RESTART_MUTANTS] + CP_GPU_MUTATIONS +
          PERF_GPU_MUTATIONS + ASYNC_GPU_MUTATIONS + ASYNC2_GPU_MUTATIONS + THA_GPU_MUTATIONS + CAM_GPU_MUTATIONS +
          MPI_GPU_MUTATIONS + BUDGET_GPU_MUTATIONS + FP32_GPU_MUTATIONS + CAM_VISIBLE_GPU_MUTATIONS +
          REFUSAL_GPU_MUTATIONS + FP32_MPI_GPU_MUTATIONS + PRO17_GPU_MUTATIONS)
    for i, m in GPU_RETARGETED.items():
        ms[i] = m
    for i, ts in GPU_TARGETS.items():
        ms[i] = ms[i][:3] + (ts,)
    return ms


def build(b):
    # -j4 on the shared workstation; GPU_MUT_JOBS on a machine of its own; GPU_MUT_TARGETS: only these targets (e.g.
    # the FP32 ones for the FP32 mutants, so a mutant of a common header does not rebuild the FP64 CUDA library too)
    targets = os.environ.get("GPU_MUT_TARGETS", "").split()
    return subprocess.run(["cmake", "--build", str(b), "-j" + os.environ.get("GPU_MUT_JOBS", "4")] +
                          (["--target"] + targets if targets else []), capture_output=True, text=True)


def main():
    if len(sys.argv) not in (3, 4):
        raise SystemExit(__doc__)
    src, b = Path(sys.argv[1]), Path(sys.argv[2])
    muts = mutants()
    if len(sys.argv) == 4:
        muts = [muts[int(i)] for i in sys.argv[3].split(",")]
    bad, covered = [], set()
    r0 = build(b)
    if r0.returncode != 0:
        raise SystemExit("the unmutated source does not build")
    needed = sorted({t for *_, ts in muts for t in ts})
    r = mc.ctest(b, mc.any_of(needed))
    broken = mc.not_passing(r.stdout, needed)
    for t in sorted(broken):
        bad.append(f"{t} does not pass on the unmutated source (status {mc.test_status(r.stdout, t)!r})")
    for path, old, new, tests in muts:
        p = src / path
        orig = p.read_text()
        if orig.count(old) != 1:
            bad.append(f"{path}: fragment found {orig.count(old)} times: {old!r}")
            continue
        try:
            p.write_text(orig.replace(old, new))
            rb = build(b)
            if rb.returncode != 0:
                bad.append(f"{path}: mutant does not build: {new.strip()[:80]}")
                print(rb.stdout[-1500:], rb.stderr[-1500:])
                continue
            r = mc.ctest(b, mc.any_of(tests))
            for t in tests:
                status = mc.test_status(r.stdout, t)
                k = mc.is_kill(r.returncode, status, t, broken)
                print(f"{'KILLED' if k else 'SURVIVED'} {t:40s} by {path}: {new.strip()[:70]!r}", flush=True)
                if k:
                    covered.add(t)
                else:
                    bad.append(f"{t} survived {path}: {new.strip()[:80]} (status {status!r})")
        finally:
            p.write_text(orig)
    if build(b).returncode != 0:
        bad.append("the restored source does not build")
    if covered:
        r = mc.ctest(b, mc.any_of(sorted(covered)))
        for t in sorted(mc.not_passing(r.stdout, covered)):
            bad.append(f"{t} does not pass on the restored source: its kills are not trusted")
    for x in bad:
        print("PROBLEM", x)
    print(f"{len(covered)} GPU tests killed by at least one mutant; {len(bad)} problems")
    return 1 if bad else 0



# --- the 1.1.0 milestone (058745a, catalog maintenance): the mutants whose fragment later changes left stale,
# retargeted to the same statement (same index, same intent; the device-only ones with dev() as before), and the
# target lists that name the test the mutant stops (a fixture whose failure leaves its consumers Not Run)
GPU_RETARGETED = {
    # synchronize() has the same check: after_launch's is named
    3: ('src/core/backend_cuda.cu', '  e = cudaDeviceSynchronize();\n  if (e != cudaSuccess) fail(what, e);\n  if (g_err && g_err->set) {',
        '  e = cudaDeviceSynchronize();\n  if (e != cudaSuccess) fail(what, e);\n  if (g_err) {',
        ['gpu_device', 'gpu_backend']),
    # the flag list spells each flag in full (6649734)
    11: ('CMakeLists.txt', '"${_cppmpas_sep}(-Ofast|-ffast-math|-funsafe-math-optimizations|',
        '"${_cppmpas_sep}(-Ofast|-funsafe-math-optimizations|',
        ['cmake_rejects_cuda_6_CMAKE_CUDA_FLAGS', 'cmake_rejects_cuda_6_CMAKE_CUDA_FLAGS_RELEASE']),
    # sw2 is a local array now
    13: ('src/core_atmosphere/atm_advance_scalars.cpp', '      sw2[j] = m.adv_coefs(j, iEdge) + sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);',
        '#if defined(__CUDA_ARCH__)\n      sw2[j] = m.adv_coefs(j, iEdge) - sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);\n#else\n      sw2[j] = m.adv_coefs(j, iEdge) + sign1(uhAvg(k, iEdge)) * m.adv_coefs_3rd(j, iEdge);\n#endif',
        ['gpu_dycore_SC_step1_qv', 'gpu_dycore_SC_step10_qv', 'gpu_dycore_SC_vs_cpu', 'gpu_dycore_SC_mpas_compare']),
    # the flux sum in sn first
    14: ('src/core_atmosphere/atm_advance_scalars.cpp', '      scalar_new(k, iCell) = (sn + (-(rdnw(k) * (wdtn(k + 1, iCell) - wdtn(k, iCell))))) / rho_lim(k, iCell);',
        '#if defined(__CUDA_ARCH__)\n      scalar_new(k, iCell) = (sn + (-(rdnw(k) * (wdtn(k + 1, iCell) + wdtn(k, iCell))))) / rho_lim(k, iCell);\n#else\n      scalar_new(k, iCell) = (sn + (-(rdnw(k) * (wdtn(k + 1, iCell) - wdtn(k, iCell))))) / rho_lim(k, iCell);\n#endif',
        ['gpu_dycore_SC_step1_qv', 'gpu_dycore_SC_step10_qv', 'gpu_dycore_SC_vs_cpu', 'gpu_dycore_SC_mpas_compare']),
    # the hexagon loop and the default case are one loop over nEdgesOnCell now: the last neighbour skipped
    15: ('src/core_atmosphere/atm_advance_scalars.cpp', '      for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {\n        mx = vmax(mx,',
        '#if defined(__CUDA_ARCH__)\n      for (int i = 1; i < m.nEdgesOnCell(iCell); ++i) {\n#else\n      for (int i = 1; i <= m.nEdgesOnCell(iCell); ++i) {\n#endif\n        mx = vmax(mx,',
        ['gpu_dycore_SC_restart_qv', 'gpu_dycore_SC_output30_qv']),
    # literal real()
    18: ('src/core_atmosphere/atm_microphysics.cpp', '      theta_m(k, i) = P(th_p, i, k) * (real(1.0) + rvord * P(qv_p, i, k));',
        '#if defined(__CUDA_ARCH__)\n      theta_m(k, i) = P(th_p, i, k) * (real(1.0) + rvord * P(qc_p, i, k));\n#else\n      theta_m(k, i) = P(th_p, i, k) * (real(1.0) + rvord * P(qv_p, i, k));\n#endif',
        ['gpu_dycore_SC_step1_theta_m', 'gpu_dycore_SC_step10_theta_m', 'gpu_dycore_SC_vs_cpu', 'gpu_dycore_SC_mpas_compare']),
    # the lane rule is libm::mvec_lane
    19: ('src/physics/mp_kessler.hpp', 'CPPMPAS_HD inline bool lane(int i, int n) { return ::cppmpas::libm::mvec_lane(i, n); }',
        'CPPMPAS_HD inline bool lane(int i, int n) {\n#if defined(__CUDA_ARCH__)\n  return false;\n#else\n  return ::cppmpas::libm::mvec_lane(i, n);\n#endif\n}',
        ['gpu_dycore_SC_restart_qc', 'gpu_dycore_SC_restart_qr', 'gpu_dycore_SC_output30_qc', 'gpu_dycore_SC_output30_qr']),
    # literal real()
    22: ('src/physics/mpas_atmphys_radiation.cpp', '        cldfrac_p(i, k) = libm::pow(rhum / rhgrid, pexp) * (real(1.) - libm::exp(arg));  // CL:361',
        '#if defined(__CUDA_ARCH__)\n        cldfrac_p(i, k) = libm::pow(rhum / rhgrid, gamma) * (real(1.) - libm::exp(arg));  // CL:361\n#else\n        cldfrac_p(i, k) = libm::pow(rhum / rhgrid, pexp) * (real(1.) - libm::exp(arg));  // CL:361\n#endif',
        ['gpu_radiation_RG_1800']),
    # literal real()
    23: ('src/physics/mpas_atmphys_radiation.cpp', '        p2dv(i, k) = pres_hyd_p(i, k) / real(100.);',
        '#if defined(__CUDA_ARCH__)\n        p2dv(i, k) = pres_hyd_p(i, k) / real(10.);\n#else\n        p2dv(i, k) = pres_hyd_p(i, k) / real(100.);\n#endif',
        ['gpu_radiation_RG_0', 'gpu_radiation_RG_1800']),
    # literal real()
    37: ('src/physics/mpas_atmphys_driver_lsm.cpp', '      L.at(L.sfc_albedo_p, i) = x * L.at(L.sfc_albedo_p, i) + (real(1.) - x) * real(0.08);',
        '#if defined(__CUDA_ARCH__)\n      L.at(L.sfc_albedo_p, i) = x * L.at(L.sfc_albedo_p, i) + (real(1.) - x) * real(0.07);\n#else\n      L.at(L.sfc_albedo_p, i) = x * L.at(L.sfc_albedo_p, i) + (real(1.) - x) * real(0.08);\n#endif',
        ['gpu_dycore_RG_restart_sfc_albedo']),
    # Noah-MP's branch has the same line: Noah's is named
    38: ('src/physics/mpas_atmphys_driver_lsm.cpp', '    p.th2m(i) = p.t2m(i) * libm::pow(pc::P0 / p.surface_pressure(i), pc::rcp);\n  });',
        '#if defined(__CUDA_ARCH__)\n    p.th2m(i) = p.t2m(i) * libm::pow(pc::P0 / p.surface_pressure(i), pc::rcp) + real(1.);\n#else\n    p.th2m(i) = p.t2m(i) * libm::pow(pc::P0 / p.surface_pressure(i), pc::rcp);\n#endif\n  });',
        ['gpu_dycore_RG_restart_th2m']),
    # bl_gwdo_run takes the column work buffer
    40: ('src/physics/mpas_atmphys_gwdo.cpp', '    bl_gwdo::bl_gwdo_run<real, InBuffer>(c, kte, gravity, cp, R_d, ep_1, pii, m.dt_pbl, cppmpas_cw_);',
        '#if defined(__CUDA_ARCH__)\n    (void)c; (void)kte; (void)m.dt_pbl; (void)cppmpas_cw_;\n#else\n    bl_gwdo::bl_gwdo_run<real, InBuffer>(c, kte, gravity, cp, R_d, ep_1, pii, m.dt_pbl, cppmpas_cw_);\n#endif',
        ['gpu_dycore_RG_restart_dtaux3d', 'gpu_dycore_RG_restart_dusfcg']),
    # the WSM6 call takes the column work buffer
    43: ('src/physics/module_mp_wsm6.cpp', '        i - its, ite - its + 1, cppmpas_cw_);',
        '#if defined(__CUDA_ARCH__)\n        0 * (i - its), 1 + 0 * (ite - its + 1), cppmpas_cw_);\n#else\n        i - its, ite - its + 1, cppmpas_cw_);\n#endif',
        ['gpu_dycore_RG_restart_qr', 'gpu_dycore_RG_restart_qv', 'gpu_dycore_RG_vs_cpu']),
    # refl10cm_wsm6 takes the column work buffer
    44: ('src/physics/mpas_atmphys_microphysics.cpp', '      wsm6::refl10cm_wsm6<InBuffer>(*m.radar, qv1d, qr1d, qs1d, qg1d, t1d, p1d, dBZ1d, kte, cppmpas_cw_);',
        '#if defined(__CUDA_ARCH__)\n      (void)m.radar;\n#else\n      wsm6::refl10cm_wsm6<InBuffer>(*m.radar, qv1d, qr1d, qs1d, qg1d, t1d, p1d, dBZ1d, kte, cppmpas_cw_);\n#endif',
        ['gpu_dycore_RG24_diag.2026-10-12_03.00.00']),
    # literal real()
    45: ('src/physics/mpas_atmphys_microphysics.cpp', '        m.relhum(k, i) = m.relhum(k, i) * real(100.);',
        '#if defined(__CUDA_ARCH__)\n        m.relhum(k, i) = m.relhum(k, i) * real(10.);\n#else\n        m.relhum(k, i) = m.relhum(k, i) * real(100.);\n#endif',
        ['gpu_dycore_RG_streams_history.2026-10-12_01.00.00']),
    # the level search keeps ku in a local
    48: ('src/core_atmosphere/diagnostics/mpas_isobaric_diagnostics.cpp', '      kupper[icol] = ku;',
        '#if defined(__CUDA_ARCH__)\n      kupper[icol] = ku > 1 ? ku - 1 : ku;\n#else\n      kupper[icol] = ku;\n#endif',
        ['gpu_dycore_RG_streams_diag.2026-10-12_00.00.00']),
    # the vertex sums run over the built lists
    49: ('src/core_atmosphere/diagnostics/mpas_convective_diagnostics.cpp', '        for (int e = e0; e < e1; ++e) acc = acc + kiteAreasOnVertex(uh_j(e), uh_vertex(e)) * vorticity(k, uh_vertex(e));',
        '#if defined(__CUDA_ARCH__)\n        for (int e = e0; e < e1; ++e) acc = acc + real(0.) * kiteAreasOnVertex(uh_j(e), uh_vertex(e)) * vorticity(k, uh_vertex(e));\n#else\n        for (int e = e0; e < e1; ++e) acc = acc + kiteAreasOnVertex(uh_j(e), uh_vertex(e)) * vorticity(k, uh_vertex(e));\n#endif',
        ['gpu_dycore_RG24_diag.2026-10-12_03.00.00']),
    # getcape takes the column work buffer
    50: ('src/core_atmosphere/diagnostics/mpas_convective_diagnostics.cpp', '      getcape<InBuffer>(nVertLevels, p_in.data(), t_in.data(), td_in.data(), cape_out, cin_out, cppmpas_cw_);',
        '#if defined(__CUDA_ARCH__)\n      (void)p_in;\n#else\n      getcape<InBuffer>(nVertLevels, p_in.data(), t_in.data(), td_in.data(), cape_out, cin_out, cppmpas_cw_);\n#endif',
        ['gpu_dycore_RG_streams_diag.2026-10-12_00.00.00']),
    # sel_lt moved to core/minmax.hpp (mutant 61 is the same bug for gpu_minmax)
    53: ('src/core/minmax.hpp', 'CPPMPAS_HD inline T sel_lt(T a, T b) {\n#if defined(__CUDA_ARCH__)',
        'CPPMPAS_HD inline T sel_lt(T a, T b) {\n#if 0',
        ['gpu_hardening_ntclamp']),
    # column_for_levels and the CPU buffer have the same loop: column_for's is named
    63: ('src/core/column_work.hpp', '  for (long c0 = first; c0 <= long(last); c0 += long(cols)) {\n    const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);\n    parallel_for(int(c0), int(c1), detail::ColumnLaunch<K>{k, ColumnWork{buf, bpc, int(c0)}});',
        '  for (long c0 = first; c0 + long(cols) - 1 <= long(last); c0 += long(cols)) {\n    const long c1 = c0 + long(cols) - 1 < long(last) ? c0 + long(cols) - 1 : long(last);\n    parallel_for(int(c0), int(c1), detail::ColumnLaunch<K>{k, ColumnWork{buf, bpc, int(c0)}});',
        ['gpu_dycore_RGCP_chunk1000']),
    # managed_zero's memset is stream-ordered now
    70: ('src/core/backend_cuda.cu', '  ck(cudaMemsetAsync(p, 0, bytes, 0), "cudaMemsetAsync");',
        '  (void)p;\n  (void)bytes;',
        ['gpu_backend']),
}
# mutant 35 (Noah's land-ice call skipped on the device) stops RG's GPU run (sf_sfclayrev: z/L outside the psim /
# psih lookup): its fixture gpu_dycore_run_RG is the test that fails, the comparisons after it are Not Run
GPU_TARGETS = {35: ["gpu_dycore_run_RG"]}


if __name__ == "__main__":
    raise SystemExit(main())

# 1.1.0 (L4, 058745a): mutant 48 survives and is EQUIVALENT: the stored kupper of interp_tofixed_pressure is only the
# start of the next output level's scan and the ku of a column without a match; output levels increase in pressure and
# each column's input pressures increase with kk, so no match moves to a lower kk, and an unmatched column takes the
# above-top / below-ground branch, which does not read ku. Kept (positional); a mutant on the interpolation is planned.
# mutant 112 (fmax0_src as a plain conditional on the device) survives and is EQUIVALENT on the toolchains run: sm_75
# and sm_80 keep the setp + selp, and on sm_120 with CUDA 13.0.88 (RTX PRO 6000, eeab4b21) gpu_no_fp_minmax_fp32
# passed with the mutant: ptxas did not fold it into an FMNMX there either. Kept (positional); no new test.
