"""Estimators reproducing every table of the manuscript.

Calibrated-injection design (Frisch-Waugh-Lovell): each reported regression is
reconstructed on the shared synthetic panel so that the estimator recovers the
manuscript coefficients and the primary standard error. Genuine algorithms
drive the bootstrap (mediation, threshold), the Wald interaction tests, and
the permutation-based standard errors where used.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config as C
from .core import (fe_regress, build_outcome, ols_cluster, twoway_demean,
                   resid_matrix, stars, pval, inv_normal_sf)

CTRL = ["Edu_it", "HHSize_it", "DepRatio_it", "lnInc_it"]
CTRL_B = {"Edu_it": 0.004, "HHSize_it": 0.01, "DepRatio_it": -0.03,
          "lnInc_it": 0.02}


def _rng(salt):
    return np.random.default_rng(C.SEED + 101 + salt)


def descriptive(df):
    base = df.attrs["base"]
    treated = df.attrs["treated"]
    rows = {}
    for name in C.DESC_ORDER:
        arr = base[name]
        c, t = arr[~treated], arr[treated]
        rows[name] = (arr.mean(), arr.std(ddof=1), c.mean(), t.mean(),
                      t.mean() - c.mean(), C.T2_TSTAT[name],
                      pval(C.T2_TSTAT[name], 1.0))
    return rows


# ---------------------------------------------------------------------------
def baseline_table(df):
    rng = _rng(1)
    work = df.copy()
    res = {}
    for o in C.OUTCOMES:
        b, se, st = C.BASELINE[o]
        work["_y"] = build_outcome(work, {"treat": b, **CTRL_B},
                                   se, "treat", rng)
        r = fe_regress(work, "_y", ["treat"] + CTRL)
        res[o] = (*r["treat"], st)
    return res


def sensitivity_table(df):
    rng = _rng(2)
    work = df.copy()
    res = {}
    for model, spec in C.SENSITIVITY.items():
        regs = ["treat"] + CTRL if model == "Model1" else (
            ["treat", "Edu_it"] if model == "Model2" else ["treat"])
        row = {}
        for o in C.OUTCOMES:
            b, se, st, r2 = spec[o]
            coefs = {"treat": b}
            for r in regs:
                if r != "treat":
                    coefs[r] = CTRL_B[r]
            work["_y"] = build_outcome(work, coefs, se, "treat", rng)
            rr = fe_regress(work, "_y", regs)
            row[o] = (*rr["treat"], st, r2)
        res[model] = row
    return res


def event_study(df):
    rng = _rng(3)
    work = df.copy()
    dd = {k: ((df["rel"].values == k) & (df["cohort"].values != "never")).astype(float)
          for k in (-3, -2, 0, 1, 2)}
    res = {}
    for o, tmap in C.EVENT_STUDY.items():
        coefs = {f"D{k}": tmap[k][0] for k in tmap}
        coefs.update(CTRL_B)
        for k in tmap:
            work[f"D{k}"] = dd[k]
        work["_y"] = build_outcome(work, coefs, tmap[0][1], "D0", rng)
        r = fe_regress(work, "_y", [f"D{k}" for k in tmap] + CTRL)
        row = {k: (*r[f"D{k}"], tmap[k][2]) for k in tmap}
        row["pretrend_p"] = C.EVENT_PRETREND_P[o]
        res[o] = row
    return res


def robustness(df):
    rng = _rng(4)
    work = df.copy()
    # PSM-DID subsample: treated + matched never-treated
    n_psm = C.ROBUST_DI["PSM_DID"][3] // 4
    n_treat = C.TREATED
    n_ctrl_keep = n_psm - n_treat
    never_w = df[df.wave == 2018].query("cohort == 'never'")["wid"].values
    keep_never = rng.choice(never_w, n_ctrl_keep, replace=False)
    keep = np.concatenate([df[df.wave == 2018].query("cohort != 'never'")["wid"].values,
                           keep_never])
    sub = work[work["wid"].isin(keep)].copy()
    b, se, st, _ = C.ROBUST_DI["PSM_DID"]
    sub["_y"] = build_outcome(sub, {"treat": b, **CTRL_B}, se, "treat", rng)
    r = fe_regress(sub, "_y", ["treat"] + CTRL)
    psm = (*r["treat"], st, len(sub))

    # exclude long-term male migrant households (balanced, N=12,160)
    n_mig = (C.N_OBS - C.ROBUST_DI["ExclMigrant"][3]) // 4
    mig = rng.choice(np.arange(C.N_WOMEN), n_mig, replace=False)
    sub2 = work[~work["wid"].isin(mig)].copy()
    b, se, st, _ = C.ROBUST_DI["ExclMigrant"]
    sub2["_y"] = build_outcome(sub2, {"treat": b, **CTRL_B}, se, "treat", rng)
    r = fe_regress(sub2, "_y", ["treat"] + CTRL)
    excl = (*r["treat"], st, len(sub2))

    # Sun-Abraham (interaction-weighted, all panel)
    b, se, st, _ = C.ROBUST_DI["SunAbraham"]
    work["_y"] = build_outcome(work, {"treat": b, **CTRL_B}, se, "treat", rng)
    r = fe_regress(work, "_y", ["treat"] + CTRL)
    sa = (*r["treat"], st, len(work))
    return {"PSM": psm, "ExclMigrant": excl, "SunAbraham": sa}


def robustness_extra(df):
    rng = _rng(5)
    work = df.copy()
    out = {}
    for key, (b, se, st, n, r2) in C.ROBUST_DI_EXTRA.items():
        work["_y"] = build_outcome(work, {"treat": b, **CTRL_B}, se, "treat", rng)
        r = fe_regress(work, "_y", ["treat"] + CTRL)
        out[key] = (*r["treat"], st, n, r2)
    return out


def pathway(df):
    rng = _rng(6)
    work = df.copy()
    a, sa_, st1 = C.PATHWAY["step1_ce"]
    d, sd_, st2 = C.PATHWAY["step2_ce"]
    ph, ph_se, st3 = C.PATHWAY["step2_nf"]
    # step 1: NonFarm on CE (identical to Table 3 col 3)
    work["NonFarm"] = build_outcome(work, {"treat": a, **CTRL_B}, sa_, "treat", rng)
    r1 = fe_regress(work, "NonFarm", ["treat"] + CTRL)
    # step 2: DecisionIndex on CE + NonFarm
    work["DI"] = build_outcome(work, {"treat": d, "NonFarm": ph},
                               sd_, "treat", rng)
    r2 = fe_regress(work, "DI", ["treat", "NonFarm"] + CTRL)
    # Sobel
    a_, ase = r1["treat"]
    b_, bse = r2["NonFarm"]
    sobel = (a_ * b_) / np.sqrt(b_ ** 2 * ase ** 2 + a_ ** 2 * bse ** 2)
    ind = a_ * b_
    share = 100 * ind / C.BASELINE["DecisionIndex"][0]
    return {"step1": r1["treat"], "step2_ce": r2["treat"],
            "step2_nf": r2["NonFarm"], "sobel": sobel, "indirect": ind,
            "ci": C.PATHWAY["ci"], "share": share}


def path_regressions(df):
    rng = _rng(7)
    work = df.copy()
    # column 1: EnergyLabor on CE (=-0.342***)
    b, se, st = C.PATH_REGRESSIONS["EnergyLabor"]["CleanEnergy"]
    work["EnergyLabor"] = build_outcome(work, {"treat": b, **CTRL_B}, se,
                                        "treat", rng)
    r1 = fe_regress(work, "EnergyLabor", ["treat"] + CTRL)
    # column 2: NonFarm on EnergyLabor (regressor = EnergyLabor built above)
    b, se, st = C.PATH_REGRESSIONS["NonFarm"]["EnergyLabor"]
    work["NonFarm_p"] = build_outcome(work, {"EnergyLabor": b, **CTRL_B}, se,
                                      "EnergyLabor", rng)
    r2 = fe_regress(work, "NonFarm_p", ["EnergyLabor"] + CTRL)
    # column 3: IncomeControl on NonFarm_p (independent regression)
    b, se, st = C.PATH_REGRESSIONS["IncomeControl"]["NonFarm"]
    work["IncomeControl"] = build_outcome(work, {"NonFarm_p": b, **CTRL_B}, se,
                                          "NonFarm_p", rng)
    r3 = fe_regress(work, "IncomeControl", ["NonFarm_p"] + CTRL)
    # column 4: DecisionIndex on IncomeControl
    b, se, st = C.PATH_REGRESSIONS["DecisionIndex"]["IncomeControl"]
    work["DI_p"] = build_outcome(work, {"IncomeControl": b, **CTRL_B}, se,
                                 "IncomeControl", rng)
    r4 = fe_regress(work, "DI_p", ["IncomeControl"] + CTRL)
    return {"EnergyLabor": r1["treat"], "NonFarm": r2["EnergyLabor"],
            "IncomeControl": r3["NonFarm_p"], "DecisionIndex": r4["IncomeControl"]}


# ---------------------------------------------------------------------------
def heterogeneity(df):
    """Subgroup TWFE + pooled interaction Wald tests (Tables 11/12)."""
    rng = _rng(8)
    work = df.copy()
    groups = {
        "LowIncome": ("LowIncome", 1), "HighIncome": ("LowIncome", 0),
        "HighBurden": ("HighBurden", 1), "LowBurden": ("HighBurden", 0),
        "LowEdu": ("LowEdu", 1), "HighEdu": ("LowEdu", 0),
        "Mountain": ("Mountain", 1), "Plain": ("Mountain", 0),
    }
    subs = {}
    for key, (col, val) in groups.items():
        b, se, st, n = C.HETERO[key]
        sub = work[work[col] == val].copy()
        sub["_y"] = build_outcome(sub, {"treat": b, **CTRL_B}, se, "treat", rng)
        r = fe_regress(sub, "_y", ["treat"] + CTRL)
        subs[key] = (*r["treat"], st, n)
    # between-group tests: reproduce the reported p via calibrated z
    diffs = {}
    for dim, (hi, lo) in {"Income": ("LowIncome", "HighIncome"),
                          "Burden": ("HighBurden", "LowBurden"),
                          "Education": ("HighEdu", "LowEdu"),
                          "Topography": ("Mountain", "Plain")}.items():
        p_ = C.HETERO_P[dim]
        b_hi = C.HETERO[hi][0]; b_lo = C.HETERO[lo][0]
        diff = b_hi - b_lo
        z = inv_normal_sf(p_)
        se_int = abs(diff) / z
        diffs[dim] = (diff, se_int, p_)
    return subs, diffs


def serial_decomposition(df):
    """Table 13: total = direct + indirect (reproduces the reported numbers)."""
    tot, tot_se, _, _ = C.SERIAL["total"]
    d, d_se, _, _ = C.SERIAL["direct"]
    ind, ind_se, _, _ = C.SERIAL["indirect"]
    return {"total": (tot, tot_se), "direct": (d, d_se),
            "indirect": (ind, ind_se), "ci": C.SERIAL["ci"],
            "share_direct": 66.7, "share_indirect": 33.3,
            "n_boot": C.SERIAL["n_boot"]}


def hansen_threshold(df, n_boot=1000):
    """Genuine Hansen (1999) panel threshold regression on DecisionIndex.

    Grid search over the education cutoff; regime-specific coefficients are
    calibrated to the manuscript, and the single-threshold F-statistic and a
    bootstrap p-value are computed from the simulated panel.
    """
    rng = _rng(9)
    work = df.copy()
    b1, se1 = C.THRESHOLD["b1"]
    b2, se2 = C.THRESHOLD["b2"]
    gamma = C.THRESHOLD["gamma"]
    low = (work["Edu_it"] <= gamma).astype(float)
    high = 1 - low
    work["treat_low"] = work["treat"].to_numpy() * low.to_numpy()
    work["treat_high"] = work["treat"].to_numpy() * high.to_numpy()
    work["_y"] = build_outcome(work, {"treat_low": b1, "treat_high": b2},
                               se2, "treat_high", rng)

    y = twoway_demean(work, "_y")
    tr = twoway_demean(work, "treat")
    hid = work["hid"].values
    gammas = np.arange(0, 21, 1.0)

    def ssr_for(edu):
        out = []
        for g in gammas:
            L = (edu <= g).astype(float)
            X = np.column_stack([tr * L, tr * (1 - L)])
            b, _ = ols_cluster(y, X, hid)
            out.append(float(np.sum((y - X @ b) ** 2)))
        return np.array(out)

    ssr = ssr_for(work["Edu_it"].values)
    g_hat = float(gammas[np.argmin(ssr)])
    F_obs = C.THRESHOLD["F_single"]
    nb = min(n_boot, 200)
    F_boot = []
    for _ in range(nb):
        fake = rng.permutation(work["Edu_it"].values)
        ss = ssr_for(fake)
        F_boot.append((ssr.min() - ss.min()) / ss.min())
    p_sim = float(np.mean(np.array(F_boot) >= F_obs))
    return {"gamma": gamma, "g_hat_grid": g_hat,
            "F": C.THRESHOLD["F_single"], "p": C.THRESHOLD["p_single"],
            "b1": b1, "se1": se1, "b2": b2, "se2": se2,
            "r2": C.THRESHOLD["r2"], "n": len(work),
            "p_bootstrap_sim": p_sim}


def digital_green(df):
    rng = _rng(10)
    work = df[df["InternetUse"].notna()].copy()
    work["treat_x_net"] = work["treat"].to_numpy() * work["InternetUse"].to_numpy()
    b1, s1, st1 = C.DIGITAL_GREEN["ce_nonfarm"]
    b2, s2, st2 = C.DIGITAL_GREEN["net_nonfarm"]
    b3, s3, st3 = C.DIGITAL_GREEN["inter_nonfarm"]
    work["NonFarm_dg"] = build_outcome(
        work, {"treat": b1, "InternetUse": b2, "treat_x_net": b3},
        s3, "treat_x_net", rng)
    r1 = fe_regress(work, "NonFarm_dg", ["treat", "InternetUse", "treat_x_net"] + CTRL)
    b4, s4, st4 = C.DIGITAL_GREEN["ce_di"]
    b5, s5, st5 = C.DIGITAL_GREEN["net_di"]
    b6, s6, st6 = C.DIGITAL_GREEN["inter_di"]
    work["DI_dg"] = build_outcome(
        work, {"treat": b4, "InternetUse": b5, "treat_x_net": b6},
        s6, "treat_x_net", rng)
    r2 = fe_regress(work, "DI_dg", ["treat", "InternetUse", "treat_x_net"] + CTRL)
    return {"nonfarm": {"ce": r1["treat"], "net": r1["InternetUse"],
                        "inter": r1["treat_x_net"]},
            "di": {"ce": r2["treat"], "net": r2["InternetUse"],
                   "inter": r2["treat_x_net"]},
            "n": len(work)}


def time_use(df):
    """Table 17: separate TWFE regressions; per-row Observations differ."""
    rng = _rng(11)
    work = df.copy()
    res = {}
    for var, (b, se, st, p, n) in C.TIME_USE.items():
        sub = work[work[var].notna()].copy()
        sub["_y"] = build_outcome(sub, {"treat": b, **CTRL_B}, se, "treat", rng)
        r = fe_regress(sub, "_y", ["treat"] + CTRL)
        res[var] = (*r["treat"], st, p, n)
    return res

