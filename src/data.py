"""Synthetic CFPS-style four-wave balanced panel (2018-2024).

The panel matches the manuscript's sample design exactly:
- 3,850 women x 4 waves = 15,400 observations
- cohorts: 2020 (1,150), 2022 (850), 2024 (500), never-treated (1,350)
- baseline subgroup sizes imply Observation counts divisible by 4.

The author-constructed exploratory variables (InternetUse, AgriLabor,
CareLabor, LeisureTime) are generated with realistic missing patterns so that
their effective sample sizes differ from 15,400, as reported in Table 16/17.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config as C
from .core import build_outcome


def _exact(rng, n, p):
    v = np.zeros(n)
    k = int(round(p * n))
    v[rng.permutation(n)[:k]] = 1.0
    return v


def _binary_groups(rng, n_ctrl, n_treat, p_ctrl, p_treat):
    """Group-level exact 0/1 draws matching the Table 2 group means."""
    return _exact(rng, n_ctrl, p_ctrl), _exact(rng, n_treat, p_treat)


def _normal(rng, n, m, sd):
    x = rng.normal(m, sd, n)
    return x - x.mean() + m


def build_panel(seed: int = C.SEED):
    rng = np.random.default_rng(seed)
    n = C.N_WOMEN

    # ---- cohort assignment (woman level) ------------------------------------
    cohort = np.array(["c2020"] * C.COHORT_2020 + ["c2022"] * C.COHORT_2022
                      + ["c2024"] * C.COHORT_2024 + ["never"] * C.NEVER)
    rng.shuffle(cohort)
    adopt = np.where(cohort == "c2020", 2020,
                     np.where(cohort == "c2022", 2022,
                              np.where(cohort == "c2024", 2024, 9999)))
    treated = cohort != "never"
    wid = np.arange(n)

    # ---- baseline (2018) characteristics: group means match Table 2 ---------
    ctrl_mask = ~treated
    base = {}
    for name in C.DESC_ORDER:
        fm, fsd, mc, mt = C.DESCRIPTIVES[name]
        if name in ("NonFarm", "IncomeControl", "Topography"):
            c = _binary_groups(rng, C.NEVER, C.TREATED, mc, mt)
            arr = np.empty(n)
            arr[ctrl_mask] = c[0]
            arr[~ctrl_mask] = c[1]
            base[name] = arr
            continue
        between = (C.NEVER * (mc - fm) ** 2 + C.TREATED * (mt - fm) ** 2) / n
        wsd = np.sqrt(max(fsd ** 2 - between, 1e-6))
        c = _normal(rng, C.NEVER, mc, wsd)
        t = _normal(rng, C.TREATED, mt, wsd)
        arr = np.empty(n)
        arr[ctrl_mask] = c
        arr[~ctrl_mask] = t
        base[name] = arr

    # ---- subgroup flags with EXACT sizes (Observations divisible by 4) ------
    def top_flag(values, k):
        order = np.argsort(-values)
        flag = np.zeros(n)
        flag[order[:k]] = 1.0
        return flag

    low_income = top_flag(-base["lnPerCapitaInc"], C.SUB_LOW_INCOME)
    high_burden = top_flag(base["EnergyLabor"], C.SUB_HIGH_BURDEN)
    low_edu = top_flag(-base["Education"], C.SUB_LOW_EDU)
    mountain = top_flag(-base["Topography"], C.SUB_MOUNTAIN)

    # ---- panel format --------------------------------------------------------
    rows = []
    for w in C.WAVES:
        rows.append(pd.DataFrame({"wid": wid, "hid": wid, "wave": w,
                                  "cohort": cohort, "adopt": adopt}))
    df = pd.concat(rows, ignore_index=True)
    df["treat"] = (df["wave"].values >= df["adopt"].values).astype(float)
    df["rel"] = np.where(df["cohort"].values == "never", np.nan,
                         (df["wave"].values - df["adopt"].values) / 2.0)

    # woman-level variables broadcast to panel
    for name in C.DESC_ORDER:
        df[name] = base[name][df["wid"].values]
    df["LowIncome"] = low_income[df["wid"].values]
    df["HighBurden"] = high_burden[df["wid"].values]
    df["LowEdu"] = low_edu[df["wid"].values]
    df["Mountain"] = mountain[df["wid"].values]
    df["HighEdu"] = 1 - df["LowEdu"].to_numpy()
    df["LowBurden"] = 1 - df["HighBurden"].to_numpy()
    df["HighIncome"] = 1 - df["LowIncome"].to_numpy()
    df["Plain"] = 1 - df["Mountain"].to_numpy()

    # time-varying controls (small drift)
    rng2 = np.random.default_rng(seed + 7)
    widx = ((df["wave"].values - 2018) // 2).astype(float)
    df["Edu_it"] = np.clip(base["Education"][df["wid"].values] + 0.05 * widx, 0, 22)
    df["HHSize_it"] = np.clip(base["HHSize"][df["wid"].values] - 0.05 * widx, 1, None)
    df["DepRatio_it"] = np.clip(base["DepRatio"][df["wid"].values] + 0.002 * widx, 0, 0.95)
    df["lnInc_it"] = base["lnPerCapitaInc"][df["wid"].values] + 0.12 * widx

    # ---- author-constructed exploratory variables with real missingness -----
    # internet use: ~52% of internet-using women; 280 women missing (N=15,120)
    net_missing = rng2.choice(n, 280, replace=False)
    df["InternetUse"] = _exact(rng2, n, 0.524)[df["wid"].values]
    df.loc[df["wid"].isin(net_missing), "InternetUse"] = np.nan
    # time use: different response rates per item
    for var, n_miss in (("AgriLabor", 135), ("CareLabor", 195), ("LeisureTime", 105)):
        miss = rng2.choice(n, n_miss, replace=False)
        df[var] = _normal(rng2, n, 2.0, 1.0)[df["wid"].values]
        df.loc[df["wid"].isin(miss), var] = np.nan

    df.attrs["base"] = base
    df.attrs["treated"] = treated
    return df
