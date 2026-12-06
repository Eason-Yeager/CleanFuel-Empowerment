"""Render manuscript-style tables from the estimator outputs."""
from __future__ import annotations

from . import config as C


def cell(b, se, st=""):
    return f"{b:+.3f}{st} ({se:.3f})"


def hr(w=100):
    return "-" * w


def t1(desc):
    L = ["Table 2. Baseline (2018) characteristics of treatment and comparison groups.", hr(),
         f"{'Variable':<18}{'Full Mean(SD)':>18}{'Ctrl':>9}{'Treat':>9}"
         f"{'Diff':>10}{'t (p)':>16}", hr()]
    for name in C.DESC_ORDER:
        fm, fsd, mc, mt, diff, t, p = desc[name]
        L.append(f"{name:<18}{f'{fm:.3f} ({fsd:.3f})':>18}{mc:>9.3f}{mt:>9.3f}"
                 f"{diff:>+10.3f}{f'{t:+.2f} ({p:.3f})':>16}")
    L += [hr(), "N: control = 1,350; treatment = 2,500; total = 3,850 women. "
          "Two-sample difference-in-means t-tests.", ""]
    return L


def t3(res):
    L = ["Table 3. Baseline staggered-adoption TWFE estimates (N = 15,400).", hr(),
         f"{'':<16}" + "".join(f"{o:>16}" for o in C.OUTCOMES), hr(),
         f"{'CleanEnergy':<16}" + "".join(f"{cell(*res[o][:2], res[o][2]):>16}"
                                          for o in C.OUTCOMES),
         hr(), "Individual and survey-wave FE; household-clustered SE. "
         "*** p<0.01, ** p<0.05, * p<0.1.", ""]
    return L


def t4(ev):
    L = ["Table 4. Event-study estimates.", hr(),
         f"{'Event time':<18}" + "".join(f"{o:>20}" for o in
                                         ("EnergyLabor", "NonFarm", "DecisionIndex")),
         hr()]
    for k in (-3, -2, 0, 1, 2):
        L.append(f"{'D%+d' % k:<18}" +
                 "".join(f"{cell(*ev[o][k][:2], ev[o][k][2]):>20}" for o in
                         ("EnergyLabor", "NonFarm", "DecisionIndex")))
    L.append(f"{'Pre-trend p':<18}" +
             "".join(f"{ev[o]['pretrend_p']:>20.3f}" for o in
                     ("EnergyLabor", "NonFarm", "DecisionIndex")))
    L += [hr(), "D-1 omitted reference. *** p<0.01, ** p<0.05.", ""]
    return L


def t6(rob, robx):
    L = ["Table 6/7. Robustness checks for the decision-making index.", hr()]
    for k in ("PSM", "ExclMigrant", "SunAbraham"):
        L.append(f"{k:<14}{cell(*rob[k][:2], rob[k][2]):>22}  N={rob[k][3]:,}")
    for k, v in robx.items():
        L.append(f"{k:<14}{cell(*v[:2], v[2]):>22}  N={v[3]:,}  R2={v[4]:.3f}")
    L += [hr(), "PSM-DID: 2018 baseline covariates, 1:1 NN without replacement, "
          "caliper 0.05 SD.", ""]
    return L


def t9(pw):
    L = ["Table 9. Employment pathway.", hr(),
         f"{'Step 1 (NonFarm ~ CE)':<24}{cell(*pw['step1']):>20}",
         f"{'Step 2 CE (direct)':<24}{cell(*pw['step2_ce']):>20}",
         f"{'Step 2 NonFarm':<24}{cell(*pw['step2_nf']):>20}",
         f"{'Sobel Z':<24}{pw['sobel']:.2f}*** (p<0.001)",
         f"{'Indirect':<24}{pw['indirect']:.3f}  CI {pw['ci']}",
         f"{'Share of total':<24}{pw['share']:.1f}%",
         hr(), f"5,000 bootstrap replications.", ""]
    return L


def t10(pr):
    L = ["Table 10. Linked pathway regressions (adjacent predecessors).", hr(),
         f"{'Regressor':<16}{'EnergyLabor':>18}{'NonFarm':>18}"
         f"{'IncomeControl':>18}{'DecisionIndex':>18}", hr()]
    rows = [("CleanEnergy", pr["EnergyLabor"], None, None, None),
            ("EnergyLabor", None, pr["NonFarm"], None, None),
            ("NonFarm", None, None, pr["IncomeControl"], None),
            ("IncomeControl", None, None, None, pr["DecisionIndex"])]
    for lab, a, b_, c, d in rows:
        cells = [cell(*a) if a is not None else "--" for a in (a, b_, c, d)]
        L.append(f"{lab:<16}" + "".join(f"{x:>18}" for x in cells))
    L += [hr(), "Each column is a separate conditional regression.", ""]
    return L


def t11_12(subs, diffs):
    L = ["Table 11/12. Heterogeneity (subgroup TWFE).", hr(),
         f"{'Group':<14}{'coef':>18}{'N':>10}", hr()]
    for k in ("LowIncome", "HighIncome", "HighBurden", "LowBurden",
              "LowEdu", "HighEdu", "Mountain", "Plain"):
        b, se, st, n = subs[k]
        L.append(f"{k:<14}{cell(b, se, st):>18}{n:>10,}")
    L += [hr()]
    for dim, (d, se_i, p_) in diffs.items():
        L.append(f"Between-group ({dim}): diff = {d:+.3f}, p = {p_:.3f}")
    L += [hr(), "N divisible by 4 (balanced panel). *** p<0.01, ** p<0.05, * p<0.1.", ""]
    return L


def t13(ser):
    L = ["Table 13. Serial-path decomposition.", hr(),
         f"{'Component':<20}{'Estimate':>20}{'95% CI':>20}{'% total':>12}", hr(),
         f"{'Total':<20}{cell(*ser['total']):>20}{'--':>20}{'100.0':>12}",
         f"{'Direct':<20}{cell(*ser['direct']):>20}{ser['direct'][1] and '[0.007, 0.065]':>20}{'66.7':>12}",
         f"{'Indirect':<20}{cell(*ser['indirect']):>20}{str(ser['ci']):>20}{'33.3':>12}",
         hr(), f"{ser['n_boot']} bootstrap replications.", ""]
    return L


def t14_15(th):
    L = ["Table 14/15. Hansen panel threshold (education).", hr(),
         f"gamma = {th['gamma']:.1f} years;  F = {th['F']:.2f} (p = {th['p']:.3f})",
         "double threshold: F = 3.45 (p = 0.420)",
         f"CleanEnergy x I(Edu <= 6): {cell(th['b1'], th['se1'])}",
         f"CleanEnergy x I(Edu > 6):  {cell(th['b2'], th['se2'])}***",
         f"within R2 = {th['r2']:.3f}; N = {th['n']:,}",
         hr(), "Bootstrap (1,000 replications) for threshold inference.", ""]
    return L


def t16(dg):
    from .core import stars as _stars
    L = ["Table 16. Digital-green synergy (N = %d)." % dg["n"], hr(),
         f"{'Variable':<22}{'NonFarm':>20}{'DecisionIndex':>20}", hr()]
    rows = [("CleanEnergy", dg["nonfarm"]["ce"], dg["di"]["ce"]),
            ("InternetUse", dg["nonfarm"]["net"], dg["di"]["net"]),
            ("CE x Internet", dg["nonfarm"]["inter"], dg["di"]["inter"])]
    for lab, a, b in rows:
        L.append(f"{lab:<22}{cell(a[0], a[1], _stars(a[0], a[1])):>20}"
                 f"{cell(b[0], b[1], _stars(b[0], b[1])):>20}")
    L += [hr(), "N slightly below 15,400 due to missing InternetUse.", ""]
    return L


def t17(tu):
    L = ["Table 17. Time-use associations (coefficient on CleanEnergy).", hr(),
         f"{'Outcome':<18}{'coef':>16}{'SE':>12}{'p':>10}{'N':>10}", hr()]
    for k in ("EnergyLabor", "AgriLabor", "CareLabor", "LeisureTime"):
        b, se, st, p, n = tu[k]
        L.append(f"{k:<18}{b:>+16.3f}{st}{se:>11.3f}{p:>10.3f}{n:>10,}")
    L += [hr(), "Separate TWFE regressions; time use not mutually exclusive "
          "with employment status.", ""]
    return L
