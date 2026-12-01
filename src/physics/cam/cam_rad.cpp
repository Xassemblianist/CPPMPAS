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
#include "physics/cam/cam_column_impl.hpp"
#include "physics/cam/cam_lw_detail.hpp"

namespace cppmpas::phys::cam {

using detail::c_max;
using detail::c_min;

A1 Arena::a1(int lo, int hi) {
  d_.emplace_back(new double[std::size_t(hi - lo + 1)]());
  return A1{d_.back().get(), lo};
}
A2 Arena::a2(int lo1, int hi1, int lo2, int hi2) {
  d_.emplace_back(new double[std::size_t(hi1 - lo1 + 1) * std::size_t(hi2 - lo2 + 1)]());
  return A2{d_.back().get(), lo1, hi1 - lo1 + 1, lo2};
}
A3 Arena::a3(int lo1, int hi1, int lo2, int hi2, int lo3, int hi3) {
  d_.emplace_back(new double[std::size_t(hi1 - lo1 + 1) * std::size_t(hi2 - lo2 + 1) * std::size_t(hi3 - lo3 + 1)]());
  return A3{d_.back().get(), lo1, hi1 - lo1 + 1, lo2, hi2 - lo2 + 1, lo3};
}
I1 Arena::i1(int lo, int hi) {
  i_.emplace_back(new int[std::size_t(hi - lo + 1)]());
  return I1{i_.back().get(), lo};
}
I2 Arena::i2(int lo1, int hi1, int lo2, int hi2) {
  i_.emplace_back(new int[std::size_t(hi1 - lo1 + 1) * std::size_t(hi2 - lo2 + 1)]());
  return I2{i_.back().get(), lo1, hi1 - lo1 + 1, lo2};
}

Column::Column(const CamTables& t, int pver_, int levsiz_, int num_months_, int paerlev_)
    : T(t), pver(pver_), pverp(pver_ + 1), levsiz(levsiz_), num_months(num_months_), paerlev(paerlev_) {
  q = ar_.a2(1, pver, 1, 3);
  for (A1* a : {&cld, &pmid, &lnpmid, &pdel, &this->t, &zm}) *a = ar_.a1(1, pver);
  pint = ar_.a1(1, pverp);
  lnpint = ar_.a1(1, pverp);
  ozmixmj = ar_.a2(1, levsiz, 1, num_months);
  aerosoljp = ar_.a2(1, paerlev, 1, naer_all);
  aerosoljn = ar_.a2(1, paerlev, 1, naer_all);
  for (A1* a : {&cicewp, &cliqwp, &emis, &rel, &rei}) *a = ar_.a1(1, pver);
  pmxrgn = ar_.a1(1, pverp);
  tauxcl = ar_.a1(0, pver);
  tauxci = ar_.a1(0, pver);
  for (A1* a : {&fsup, &fsupc, &fsdn, &fsdnc, &flup, &flupc, &fldn, &fldnc}) *a = ar_.a1(1, pverp);
  qrs = ar_.a1(1, pver);
  qrl = ar_.a1(1, pver);
  for (A1* a : {&o3vmr, &o3mmr, &pbr, &rh, &esat, &qsat, &n2o, &ch4, &cfc11, &cfc12}) *a = ar_.a1(1, pver);
  pnm = ar_.a1(1, pverp);
  ozmix = ar_.a1(1, levsiz);
  aerosol = ar_.a2(1, pver, 1, naer_all);
  aer_m = ar_.a2(1, pver, 1, naer);
  aer_p = ar_.a2(1, pver, 1, naer);
  aer_lev = ar_.a2(1, pverp, 1, naer);
  lw_alloc();
  sw_alloc();
}

Column::~Column() = default;

// RC:1910-2030 with cldefr (CS:1742-1789: reltab, reitab), cldems and cldovrlap. tgicewp, tgliqwp, tgwp, gwp, tpw
// and effcld feed nothing MPAS reads.
void Column::param_cldoptics_calc() {
  const int ixl = T.ixcldliq, ixi = T.ixcldice;
  double ficemr_[512];
  if (pver + 1 > 512) throw Error("param_cldoptics_calc: more than 511 levels");
  for (int k = 1; k <= pver; ++k) {
    const double gicewp = q(k, ixi) * pdel(k) / T.gravmks * 1000.0;
    const double gliqwp = q(k, ixl) * pdel(k) / T.gravmks * 1000.0;
    cicewp(k) = gicewp / c_max(0.01, cld(k));
    cliqwp(k) = gliqwp / c_max(0.01, cld(k));
    ficemr_[k] = q(k, ixi) / c_max(1.e-10, (q(k, ixi) + q(k, ixl)));
  }
  // cldefr -> reltab (CS:2306-2364)
  {
    const double rliqocean = 14.0, rliqice = 14.0, rliqland = 8.0;
    for (int k = 1; k <= pver; ++k) {
      rel(k) = rliqland + (rliqocean - rliqland) * c_min(1.0, c_max(0.0, (T.tmelt - t(k)) * 0.05));
      rel(k) = rel(k) + (rliqocean - rel(k)) * c_min(1.0, c_max(0.0, snowh * 10.));
      rel(k) = rel(k) + (rliqocean - rel(k)) * c_min(1.0, c_max(0.0, 1.0 - landm));
      rel(k) = rel(k) + (rliqice - rel(k)) * c_min(1.0, c_max(0.0, icefrac));
    }
  }
  // -> reitab (CS:2366-2389)
  for (int k = 1; k <= pver; ++k) {
    int index = int(t(k) - 179.);
    index = std::min(std::max(index, 1), 94);
    const double corr = t(k) - double(int(t(k)));
    rei(k) = retab[index - 1] * (1. - corr) + retab[index] * corr;
  }
  // cldems (CS:2102-2155; cwp = cicewp + cliqwp, fice = ficemr): the loop is vectorised over i (_ZGVbN2v_exp)
  {
    constexpr double kabsl = 0.090361;
    for (int k = 1; k <= pver; ++k) {
      const double cwp = cicewp(k) + cliqwp(k);
      const double kabsi = 0.005 + 1. / rei(k);
      const double kabs = kabsl * (1. - ficemr_[k]) + kabsi * ficemr_[k];
      emis(k) = 1. - detail::vexp(lv, -1.66 * kabs * cwp);
    }
  }
  // cldovrlap (CS:2158-2233)
  {
    bool cld_found = false;
    for (int k = 1; k <= pverp; ++k) pmxrgn(k) = 0.0;
    int n = 1;
    for (int k = 1; k <= pver; ++k) {
      const bool layer = cld(k) > 0.0;
      if (layer && !cld_found) {
        cld_found = true;
      } else if (!layer && cld_found) {
        cld_found = false;
        int cnt = 0;
        for (int kk = k; kk <= pver; ++kk) cnt += cld(kk) > 0.0 ? 1 : 0;
        if (cnt == 0) break;
        pmxrgn(n) = pint(k) * 10.;
        n = n + 1;
      }
    }
    pmxrgn(n) = pint(pverp) * 10.;
    nmxrgn = n;
  }
}

// RC:7757-7871 for this column (pmid in Pa). MPAS's routine searches every column's interval from the smallest
// kupper of the columns and stops early when every column found one (kount = ncol); a column's interval
// pin(kk) < pmid <= pin(kk+1) is unique (pin non-decreasing), and with pmid increasing with k it is at or below the
// column's kupper of the level above, so the column's own search from its kupper finds the same one. A column whose
// pmid does not increase is a hard error.
void Column::radozn() {
  int kupper = 1;
  for (int k = 1; k <= pver; ++k) {
    if (k > 1 && !(pmid(k) > pmid(k - 1))) throw Error("radozn: pmid does not increase downwards in a column");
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
void Column::radinp() {
  for (int k = 1; k <= pver; ++k) {
    pbr(k) = pmid(k) * 10.0;
    pnm(k) = pint(k) * 10.0;
  }
  pnm(pverp) = pint(pverp) * 10.0;
  constexpr double amo = 48.0000;  // RC:184
  const double vmmr = amo / T.amd;
  for (int k = 1; k <= pver; ++k) o3mmr(k) = vmmr * o3vmr(k);
}

// CS:1677-1740 (kstart..kend = 1..pver)
void Column::aqsat() {
  const double omeps = 1.0 - T.epsqs;
  for (int k = 1; k <= pver; ++k) {
    esat(k) = T.estblf(t(k));
    qsat(k) = T.epsqs * esat(k) / (pmid(k) - omeps * esat(k));
    qsat(k) = c_min(1.0, qsat(k));
    if (qsat(k) < 0.0) {
      qsat(k) = 1.0;
      esat(k) = pmid(k);
    }
  }
}

// CS:1914-2098 for this column (pint in Pa): aerosolc (paerlev, naer) on the hybrid levels m_hybi * match_ps, the mass
// mixing ratios of the layers into aerosol_mmr (pver, naer). As in radozn, MPAS's search over all columns from the
// smallest kupper with the early stop when every column found its interval (kount = ncol) gives every column the
// interval its own search from its kupper finds (m_hybi increasing, pint increasing with k: checked).
void Column::vert_interpolate(double match_ps, const A2& aerosolc, const A2& aerosol_mmr) {
  const A2& aer = aer_lev;
  int kupper = 1;
  for (int m = 1; m <= naer; ++m) aer(1, m) = aerosolc(1, m);
  for (int k = 2; k <= pver; ++k) {
    if (!(pint(k) > pint(k - 1))) throw Error("vert_interpolate: pint does not increase downwards in a column");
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
        aer(k, m) = 0.0;
      } else {
        const double dpu = pint(k) - m_hybi[kupper - 1] * match_ps;
        const double dpl = m_hybi[kupper] * match_ps - pint(k);
        aer(k, m) = (aerosolc(kupper, m) * dpl + aerosolc(kupper + 1, m) * dpu) / (dpl + dpu);
      }
    }
  }
  for (int m = 1; m <= naer; ++m) aer(pverp, m) = 0.;
  for (int m = 1; m <= naer; ++m)
    for (int k = 1; k <= pver; ++k)
      if (aer(k, m) < 1.e-40) aer(k, m) = 0.;
  for (int m = 1; m <= naer; ++m) {
    for (int k = 1; k <= pver; ++k) {
      double AER_diff = aer(k, m) - aer(k + 1, m);
      if (std::fabs(AER_diff) < 1e-15 * aer(1, m)) AER_diff = 0.;
      const double m_to_mmr = T.gravmks / (pint(k + 1) - pint(k));
      aerosol_mmr(k, m) = AER_diff * m_to_mmr;  // (< 0: messages to unit 6 only)
    }
  }
}

// RC:988-1169 for this column (the month factors of the call in c; pint in Pa): aerosol (pver, naer_all)
void Column::get_aerosol(const CamCall& c) {
  vert_interpolate(m_psjp, aerosoljp, aer_m);
  vert_interpolate(m_psjn, aerosoljn, aer_p);
  for (int m = 1; m <= naer; ++m)
    for (int k = 1; k <= pver; ++k) aerosol(k, m) = aer_m(k, m) * c.aer_fact1 + aer_p(k, m) * c.aer_fact2;
  // background (CS:1792-1871) into idxBG; tauback = 0 (CS:44)
  {
    if (T.mxaerl == 0) throw Error("CAMrad abort: mxaerl equals 0 in subroutine background");
    const int pverr = pver, pverrp = pverp;
    constexpr double tauback = 0.;
    const double mass2mmr = T.gravmks / (pint(pverrp) - pint(pverrp - T.mxaerl));
    for (int k = 1; k <= pverr; ++k) {
      if (k >= pverrp - T.mxaerl) {
        const double mass = tauback / (1.e3 * T.kbg[idxVIS - 1]);
        aerosol(k, T.idxBG) = mass2mmr * mass;
      } else {
        aerosol(k, T.idxBG) = 0.;
      }
    }
  }
  for (int k = 1; k <= pver; ++k) aerosol(k, T.idxVOLC) = 0.;
  // scale_aerosols with get_int_scales (CS:1873-1912): every scale 1 (sulscl = carscl = ssltscl = dustscl = volcscl
  // = 1, CS:47-53)
  double scales[naer_all + 1];
  for (int m = 1; m <= naer_all; ++m) scales[m] = 1.;
  scales[T.idxBG] = 1.;
  scales[T.idxSUL] = 1.;
  scales[T.idxSSLT] = 1.;
  for (int m = T.idxCARBONfirst; m <= T.idxCARBONfirst + numCARBON - 1; ++m) scales[m] = 1.;
  for (int m = T.idxDUSTfirst; m <= T.idxDUSTfirst + numDUST - 1; ++m) scales[m] = 1.;
  scales[T.idxVOLC] = 1.;
  for (int m = 1; m <= naer_all; ++m)
    for (int k = 1; k <= pver; ++k) aerosol(k, m) = scales[m] * aerosol(k, m);
}

// RC:1426-1909 (radforce = trace_gas = .false.)
void Column::radctl(const CamCall& c) {
  co2vmr_ = c.co2vmr;
  // oznint (RC:917-986) for this column
  for (int k = 1; k <= levsiz; ++k) ozmix(k) = ozmixmj(k, c.oz_nm) * c.oz_fact1 + ozmixmj(k, c.oz_np) * c.oz_fact2;
  radozn();
  radinp();
  if (c.dosw) {
    aqsat();
    const double epsilo = T.epsilo;
    for (int k = 1; k <= pver; ++k)
      rh(k) = q(k, 1) / qsat(k) * ((1.0 - epsilo) * qsat(k) + epsilo) / ((1.0 - epsilo) * q(k, 1) + epsilo);
    get_aerosol(c);
    // aerosol_indirect (RC:1172-1310): its object code is an empty routine (outputs nothing)
    radcswmx(c);
    solin_ = solin_ * 1.e-3;
    fsds = fsds * 1.e-3;
    fsnt = fsnt * 1.e-3;
    fsns = fsns * 1.e-3;
    fsntoa_ = fsntoa_ * 1.e-3;
    fsntoac_ = fsntoac_ * 1.e-3;
    swcf = fsntoa_ - fsntoac_;
    for (int k = 1; k <= pverp; ++k) {
      fsup(k) = fsup(k) * 1.e-3;
      fsupc(k) = fsupc(k) * 1.e-3;
      fsdn(k) = fsdn(k) * 1.e-3;
      fsdnc(k) = fsdnc(k) * 1.e-3;
    }
  }
  if (c.dolw) {
    get_aerosol(c);  // radclwmx reads only aerosol(:,:,idxVOLC) (0)
    trcmix();
    radclwmx(c);
    flnt = flnt * 1.e-3;
    flut = flut * 1.e-3;
    flutc_ = flutc_ * 1.e-3;
    flns = flns * 1.e-3;
    flwds = flwds * 1.e-3;
    lwcf = flutc_ - flut;
    for (int k = 1; k <= pverp; ++k) {
      flup(k) = flup(k) * 1.e-3;
      flupc(k) = flupc(k) * 1.e-3;
      fldn(k) = fldn(k) * 1.e-3;
      fldnc(k) = fldnc(k) * 1.e-3;
    }
  }
}

}  // namespace cppmpas::phys::cam
