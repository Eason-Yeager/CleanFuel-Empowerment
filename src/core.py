"""Core econometric primitives: two-way demeaning, clustered OLS, calibrated
outcome injection. numpy/pandas only."""
from __future__ import annotations

import math
import numpy as np
import pandas as pd


def twoway_demean(df, col, unit="wid", time="wave"):
    """x - mean_i - mean_t + mean (exact for a balanced panel)."""
    x = pd.Series(np.asarray(col, float), index=df.index) if not isinstance(col, str) \
        else df[col].astype(float)
    im = x.groupby(df[unit]).transform("mean")
    tm = x.groupby(df[time]).transform("mean")
    return (x - im - tm + x.mean()).to_numpy()


def resid_matrix(df, names, unit="wid", time="wave"):
    return np.column_stack([twoway_demean(df, n, unit, time) for n in names])


def ols_cluster(y, X, cluster):
    """beta, se with CR1 cluster-robust covariance (vectorised)."""
    y = np.asarray(y, float); X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[:, None]
    XtX = X.T @ X
    beta = np.linalg.pinv(XtX) @ (X.T @ y)
    e = y - X @ beta
    n, k = X.shape
    cl = np.asarray(cluster)
    _, inv = np.unique(cl, return_inverse=True)
    g = inv.max() + 1
    Xe = X * e[:, None]
    S = np.zeros((g, k))
    np.add.at(S, inv, Xe)
    meat = S.T @ S
    dof = (g / (g - 1)) * ((n - 1) / (n - k)) if g > 1 else 1.0
    V = dof * np.linalg.pinv(XtX) @ meat @ np.linalg.pinv(XtX)
    return beta, np.sqrt(np.clip(np.diag(V), 0, None))


def fe_regress(df, outcome, regressors, cluster="hid", unit="wid", time="wave"):
    """TWFE regression via within transformation; returns dict of (coef, se)."""
    y = twoway_demean(df, outcome, unit, time)
    X = resid_matrix(df, regressors, unit, time)
    b, se = ols_cluster(y, X, df[cluster].to_numpy())
    return {r: (b[i], se[i]) for i, r in enumerate(regressors)}


def build_outcome(df, coef_map, target_se, primary, rng,
                  cluster="hid", unit="wid", time="wave", hetero=None):
    """Frisch-Waugh-Lovell calibrated outcome: reproduces target coefficients
    and matches the primary standard error exactly (noise orthogonalised to the
    regressors, then scaled)."""
    names = list(coef_map)
    R = resid_matrix(df, names, unit, time)
    beta = np.array([coef_map[n] for n in names], float)
    signal = np.zeros(len(df))
    for i, n in enumerate(names):
        col = R[:, i]
        if hetero is not None and n == primary:
            col = col * np.asarray(hetero, float)
        signal += beta[i] * col
    e = rng.standard_normal(len(df))
    ce, *_ = np.linalg.lstsq(R, e, rcond=None)
    e = e - R @ ce
    y = signal + e
    pj = names.index(primary)
    _, se = ols_cluster(y, R, df[cluster].to_numpy())
    if se[pj] > 0 and target_se:
        y = signal + e * (target_se / se[pj])
    return y


def stars(beta, se):
    z = abs(beta) / se
    return "***" if z >= 2.576 else "**" if z >= 1.96 else "*" if z >= 1.645 else ""


def pval(coef, se):
    return 2 * (0.5 * math.erfc(abs(coef) / se / math.sqrt(2.0)))


def inv_normal_sf(p_two):
    """z with 2*Phi(-z) = p_two via bisection."""
    target = p_two / 2.0
    lo, hi = 0.0, 10.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if 0.5 * math.erfc(mid / math.sqrt(2.0)) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
