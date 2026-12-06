// SPDX-License-Identifier: GPL-3.0-or-later
// CAM radiation of one column (cam_column.hpp): radctl (RC:1426-1909), param_cldoptics_calc (RC:1910-2030) with
// cldefr / reltab / reitab (CS:1742-1789, 2306-2389), cldems (CS:2102-2155) and cldovrlap (CS:2158-2233), radozn
// (RC:7757-7871), radinp (RC:7609-7693), aqsat (CS:1677-1740), get_aerosol (RC:988-1169) with vert_interpolate,
// background, scale_aerosols and get_int_scales (CS:1792-2098). RC = physics_wrf/module_ra_cam.F,
// CS = module_ra_cam_support.F.
#include <cmath>

#include "core/error.hpp"
#include "core/libm.hpp"
#include "physics/cam/cam_column.hpp"
#include "physics/cam/cam_lw_detail.hpp"

namespace cppmpas::phys::cam {

using detail::c_max;
using detail::c_min;

// CPU and CUDA: the arrays in the column's bytes (cam_column.hpp), in the order Arena handed them out before
CPPMPAS_HD Column::Column(const CamTables& t, int pver_, int levsiz_, int num_months_, int paerlev_, char* work,
                          std::size_t bytes)
    : T(t), pver(pver_), pverp(pver_ + 1), levsiz(levsiz_), num_months(num_months_), paerlev(paerlev_),
      ar_(work, bytes) {
  q = ar_.a2(1, pver, 1, 3);
  cld = ar_.a1(1, pver);
  pmid = ar_.a1(1, pver);
  lnpmid = ar_.a1(1, pver);
  pdel = ar_.a1(1, pver);
  this->t = ar_.a1(1, pver);
  zm = ar_.a1(1, pver);
  pint = ar_.a1(1, pverp);
  lnpint = ar_.a1(1, pverp);
  ozmixmj = ar_.a2(1, levsiz, 1, num_months);
  aerosoljp = ar_.a2(1, paerlev, 1, naer_all);
  aerosoljn = ar_.a2(1, paerlev, 1, naer_all);
  cicewp = ar_.a1(1, pver);
  cliqwp = ar_.a1(1, pver);
  emis = ar_.a1(1, pver);
  rel = ar_.a1(1, pver);
  rei = ar_.a1(1, pver);
  pmxrgn = ar_.a1(1, pverp);
  tauxcl = ar_.a1(0, pver);
  tauxci = ar_.a1(0, pver);
  fsup = ar_.a1(1, pverp);
  fsupc = ar_.a1(1, pverp);
  fsdn = ar_.a1(1, pverp);
  fsdnc = ar_.a1(1, pverp);
  flup = ar_.a1(1, pverp);
  flupc = ar_.a1(1, pverp);
  fldn = ar_.a1(1, pverp);
  fldnc = ar_.a1(1, pverp);
  qrs = ar_.a1(1, pver);
  qrl = ar_.a1(1, pver);
  o3vmr = ar_.a1(1, pver);
  o3mmr = ar_.a1(1, pver);
  pbr = ar_.a1(1, pver);
  rh = ar_.a1(1, pver);
  esat = ar_.a1(1, pver);
  qsat = ar_.a1(1, pver);
  n2o = ar_.a1(1, pver);
  ch4 = ar_.a1(1, pver);
  cfc11 = ar_.a1(1, pver);
  cfc12 = ar_.a1(1, pver);
  pnm = ar_.a1(1, pverp);
  ozmix = ar_.a1(1, levsiz);
  aerosol = ar_.a2(1, pver, 1, naer_all);
  aer_m = ar_.a2(1, pver, 1, naer);
  aer_p = ar_.a2(1, pver, 1, naer);
  aer_lev = ar_.a2(1, pverp, 1, naer);
  ficemr = ar_.a1(1, pver);
  lw_alloc();
  sw_alloc();
}

std::size_t Column::block_bytes(const CamTables& t, int pver, int levsiz, int num_months, int paerlev) {
  const Column counted(t, pver, levsiz, num_months, paerlev, nullptr, 0);  // the arrays counted, none carved out
  return (sizeof(Column) + 7) / 8 * 8 + counted.ar_.used();
}

// RC:1910-2030 with cldefr (CS:1742-1789: reltab, reitab), cldems and cldovrlap. tgicewp, tgliqwp, tgwp, gwp, tpw
// and effcld feed nothing MPAS reads.
CPPMPAS_HD void Column::param_cldoptics_calc() {
  const int ixl = T.ixcldliq, ixi = T.ixcldice;
  for (int k = 1; k <= pver; ++k) {
    const double gicewp = q(k, ixi) * pdel(k) / T.gravmks * real(1000.0);
    const double gliqwp = q(k, ixl) * pdel(k) / T.gravmks * real(1000.0);
    cicewp(k) = gicewp / c_max(0.01, cld(k));
    cliqwp(k) = gliqwp / c_max(0.01, cld(k));
    ficemr(k) = q(k, ixi) / c_max(1.e-10, (q(k, ixi) + q(k, ixl)));
  }
  // cldefr -> reltab (CS:2306-2364)
  {
    const double rliqocean = real(14.0), rliqice = real(14.0), rliqland = real(8.0);
    for (int k = 1; k <= pver; ++k) {
      rel(k) = rliqland + (rliqocean - rliqland) * c_min(real(1.0), c_max(real(0.0), (T.tmelt - t(k)) * real(0.05)));
      rel(k) = rel(k) + (rliqocean - rel(k)) * c_min(real(1.0), c_max(real(0.0), snowh * real(10.)));
      rel(k) = rel(k) + (rliqocean - rel(k)) * c_min(real(1.0), c_max(real(0.0), real(1.0) - landm));
      rel(k) = rel(k) + (rliqice - rel(k)) * c_min(real(1.0), c_max(real(0.0), icefrac));
    }
  }
  // -> reitab (CS:2366-2389)
  for (int k = 1; k <= pver; ++k) {
    int index = int(t(k) - real(179.));
    index = index > 1 ? index : 1;  // MIN(MAX(index, 1), 94)
    index = index < 94 ? index : 94;
    const double corr = t(k) - double(int(t(k)));
    rei(k) = T.retab[index - 1] * (real(1.) - corr) + T.retab[index] * corr;
  }
  // cldems (CS:2102-2155; cwp = cicewp + cliqwp, fice = ficemr): the loop is vectorised over i (_ZGVbN2v_exp)
  {
    constexpr double kabsl = real(0.090361);
    for (int k = 1; k <= pver; ++k) {
      const double cwp = cicewp(k) + cliqwp(k);
      const double kabsi = real(0.005) + real(1.) / rei(k);
      const double kabs = kabsl * (real(1.) - ficemr(k)) + kabsi * ficemr(k);
      emis(k) = real(1.) - detail::vexp(lv, -real(1.66) * kabs * cwp);
    }
  }
  // cldovrlap (CS:2158-2233)
  {
    bool cld_found = false;
    for (int k = 1; k <= pverp; ++k) pmxrgn(k) = real(0.0);
    int n = 1;
    for (int k = 1; k <= pver; ++k) {
      const bool layer = cld(k) > real(0.0);
      if (layer && !cld_found) {
        cld_found = true;
      } else if (!layer && cld_found) {
        cld_found = false;
        int cnt = 0;
        for (int kk = k; kk <= pver; ++kk) cnt += cld(kk) > real(0.0) ? 1 : 0;
        if (cnt == 0) break;
        pmxrgn(n) = pint(k) * real(10.);
        n = n + 1;
      }
    }
    pmxrgn(n) = pint(pverp) * real(10.);
    nmxrgn = n;
  }
}

// RC:7757-7871 for this column (pmid in Pa). MPAS's routine searches every column's interval from the smallest
// kupper of the columns and stops early when every column found one (kount = ncol); a column's interval
// pin(kk) < pmid <= pin(kk+1) is unique (pin non-decreasing), and with pmid increasing with k it is at or below the
// column's kupper of the level above, so the column's own search from its kupper finds the same one. A column whose
// pmid does not increase is a hard error.
CPPMPAS_HD void Column::radozn() {
  int kupper = 1;
  for (int k = 1; k <= pver; ++k) {
    if (k > 1 && !(pmid(k) > pmid(k - 1))) kernel_fail("radozn: pmid does not increase downwards in a column");
    bool found = false;
    for (int kk = kupper; kk <= levsiz - 1; ++kk) {
      if (pin[kk - 1] < pmid(k) && pmid(k) <= pin[kk]) {
        kupper = kk;
        found = true;
        break;
      }
    }
    if (found) {
      const double dpu = pmid(k) - pin[kupper - 1];
      const double dpl = pin[kupper] - pmid(k);
      o3vmr(k) = (ozmix(kupper) * dpl + ozmix(kupper + 1) * dpu) / (dpl + dpu);
    } else if (pmid(k) < pin[0]) {
      o3vmr(k) = ozmix(1) * pmid(k) / pin[0];
    } else if (pmid(k) > pin[levsiz - 1]) {
      o3vmr(k) = ozmix(levsiz);
    } else {
      const double dpu = pmid(k) - pin[kupper - 1];
      const double dpl = pin[kupper] - pmid(k);
      o3vmr(k) = (ozmix(kupper) * dpl + ozmix(kupper + 1) * dpu) / (dpl + dpu);
    }
  }
}

// RC:7609-7693 (eccf = 1 in the CamCall)
CPPMPAS_HD void Column::radinp() {
  for (int k = 1; k <= pver; ++k) {
    pbr(k) = pmid(k) * real(10.0);
    pnm(k) = pint(k) * real(10.0);
  }
  pnm(pverp) = pint(pverp) * real(10.0);
  constexpr double amo = real(48.0000);  // RC:184
  const double vmmr = amo / T.amd;
  for (int k = 1; k <= pver; ++k) o3mmr(k) = vmmr * o3vmr(k);
}

// CS:1677-1740 (kstart..kend = 1..pver)
CPPMPAS_HD void Column::aqsat() {
  const double omeps = real(1.0) - T.epsqs;
  for (int k = 1; k <= pver; ++k) {
    esat(k) = T.estblf(t(k));
    qsat(k) = T.epsqs * esat(k) / (pmid(k) - omeps * esat(k));
    qsat(k) = c_min(real(1.0), qsat(k));
    if (qsat(k) < real(0.0)) {
      qsat(k) = real(1.0);
      esat(k) = pmid(k);
    }
  }
}

// CS:1914-2098 for this column (pint in Pa): aerosolc (paerlev, naer) on the hybrid levels m_hybi * match_ps, the mass
// mixing ratios of the layers into aerosol_mmr (pver, naer). As in radozn, MPAS's search over all columns from the
// smallest kupper with the early stop when every column found its interval (kount = ncol) gives every column the
// interval its own search from its kupper finds (m_hybi increasing, pint increasing with k: checked).
CPPMPAS_HD void Column::vert_interpolate(double match_ps, const A2& aerosolc, const A2& aerosol_mmr) {
  const A2& aer = aer_lev;
  int kupper = 1;
  for (int m = 1; m <= naer; ++m) aer(1, m) = aerosolc(1, m);
  for (int k = 2; k <= pver; ++k) {
    if (!(pint(k) > pint(k - 1))) kernel_fail("vert_interpolate: pint does not increase downwards in a column");
    bool found = false;
    for (int kk = kupper; kk <= paerlev - 1; ++kk) {
      const double v_coord = pint(k);
      if (m_hybi[kk - 1] * match_ps < v_coord && v_coord <= m_hybi[kk] * match_ps) {
        kupper = kk;
        found = true;
        break;
      }
    }
    for (int m = 1; m <= naer; ++m) {
      if (!found && pint(k) < m_hybi[0] * match_ps) {
        aer(k, m) = aerosolc(1, m);
      } else if (!found && pint(k) > m_hybi[paerlev - 1] * match_ps) {
        aer(k, m) = real(0.0);
      } else {
        const double dpu = pint(k) - m_hybi[kupper - 1] * match_ps;
        const double dpl = m_hybi[kupper] * match_ps - pint(k);
        aer(k, m) = (aerosolc(kupper, m) * dpl + aerosolc(kupper + 1, m) * dpu) / (dpl + dpu);
      }
    }
  }
  for (int m = 1; m <= naer; ++m) aer(pverp, m) = real(0.);
  for (int m = 1; m <= naer; ++m)
    for (int k = 1; k <= pver; ++k)
      if (aer(k, m) < 1.e-40) aer(k, m) = real(0.);
  for (int m = 1; m <= naer; ++m) {
    for (int k = 1; k <= pver; ++k) {
      double AER_diff = aer(k, m) - aer(k + 1, m);
      if (std::fabs(AER_diff) < real(1e-15) * aer(1, m)) AER_diff = real(0.);
      const double m_to_mmr = T.gravmks / (pint(k + 1) - pint(k));
      aerosol_mmr(k, m) = AER_diff * m_to_mmr;  // (< 0: messages to unit 6 only)
    }
  }
}

// RC:988-1169 for this column (the month factors of the call in c; pint in Pa): aerosol (pver, naer_all)
CPPMPAS_HD void Column::get_aerosol(const CamCall& c) {
  vert_interpolate(m_psjp, aerosoljp, aer_m);
  vert_interpolate(m_psjn, aerosoljn, aer_p);
  for (int m = 1; m <= naer; ++m)
    for (int k = 1; k <= pver; ++k) aerosol(k, m) = aer_m(k, m) * c.aer_fact1 + aer_p(k, m) * c.aer_fact2;
  // background (CS:1792-1871) into idxBG; tauback = 0 (CS:44)
  {
    if (T.mxaerl == 0) kernel_fail("CAMrad abort: mxaerl equals 0 in subroutine background");
    const int pverr = pver, pverrp = pverp;
    constexpr double tauback = real(0.);
    const double mass2mmr = T.gravmks / (pint(pverrp) - pint(pverrp - T.mxaerl));
    for (int k = 1; k <= pverr; ++k) {
      if (k >= pverrp - T.mxaerl) {
        const double mass = tauback / (real(1.e3) * T.kbg[idxVIS - 1]);
        aerosol(k, T.idxBG) = mass2mmr * mass;
      } else {
        aerosol(k, T.idxBG) = real(0.);
      }
    }
  }
  for (int k = 1; k <= pver; ++k) aerosol(k, T.idxVOLC) = real(0.);
  // scale_aerosols with get_int_scales (CS:1873-1912): every scale 1 (sulscl = carscl = ssltscl = dustscl = volcscl
  // = 1, CS:47-53)
  double scales[naer_all + 1];
  for (int m = 1; m <= naer_all; ++m) scales[m] = real(1.);
  scales[T.idxBG] = real(1.);
  scales[T.idxSUL] = real(1.);
  scales[T.idxSSLT] = real(1.);
  for (int m = T.idxCARBONfirst; m <= T.idxCARBONfirst + numCARBON - 1; ++m) scales[m] = real(1.);
  for (int m = T.idxDUSTfirst; m <= T.idxDUSTfirst + numDUST - 1; ++m) scales[m] = real(1.);
  scales[T.idxVOLC] = real(1.);
  for (int m = 1; m <= naer_all; ++m)
    for (int k = 1; k <= pver; ++k) aerosol(k, m) = scales[m] * aerosol(k, m);
}

// RC:1426-1909 (radforce = trace_gas = .false.)
CPPMPAS_HD void Column::radctl(const CamCall& c) {
  co2vmr_ = c.co2vmr;
  // oznint (RC:917-986) for this column
  for (int k = 1; k <= levsiz; ++k) ozmix(k) = ozmixmj(k, c.oz_nm) * c.oz_fact1 + ozmixmj(k, c.oz_np) * c.oz_fact2;
  radozn();
  radinp();
  if (c.dosw) {
    aqsat();
    const double epsilo = T.epsilo;
    for (int k = 1; k <= pver; ++k)
      rh(k) = q(k, 1) / qsat(k) * ((real(1.0) - epsilo) * qsat(k) + epsilo) / ((real(1.0) - epsilo) * q(k, 1) + epsilo);
    get_aerosol(c);
    // aerosol_indirect (RC:1172-1310): its object code is an empty routine (outputs nothing)
    radcswmx(c);
    solin_ = solin_ * real(1.e-3);
    fsds = fsds * real(1.e-3);
    fsnt = fsnt * real(1.e-3);
    fsns = fsns * real(1.e-3);
    fsntoa_ = fsntoa_ * real(1.e-3);
    fsntoac_ = fsntoac_ * real(1.e-3);
    swcf = fsntoa_ - fsntoac_;
    for (int k = 1; k <= pverp; ++k) {
      fsup(k) = fsup(k) * real(1.e-3);
      fsupc(k) = fsupc(k) * real(1.e-3);
      fsdn(k) = fsdn(k) * real(1.e-3);
      fsdnc(k) = fsdnc(k) * real(1.e-3);
    }
  }
  if (c.dolw) {
    get_aerosol(c);  // radclwmx reads only aerosol(:,:,idxVOLC) (0)
    trcmix();
    radclwmx(c);
    flnt = flnt * real(1.e-3);
    flut = flut * real(1.e-3);
    flutc_ = flutc_ * real(1.e-3);
    flns = flns * real(1.e-3);
    flwds = flwds * real(1.e-3);
    lwcf = flutc_ - flut;
    for (int k = 1; k <= pverp; ++k) {
      flup(k) = flup(k) * real(1.e-3);
      flupc(k) = flupc(k) * real(1.e-3);
      fldn(k) = fldn(k) * real(1.e-3);
      fldnc(k) = fldnc(k) * real(1.e-3);
    }
  }
}

}  // namespace cppmpas::phys::cam
