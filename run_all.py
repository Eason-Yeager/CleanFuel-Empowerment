"""End-to-end replication driver.

Usage:
    python3 run_all.py              # full run
    python3 run_all.py --fast       # quick smoke test

Outputs (./output):
    tables_output.txt   manuscript tables, reconstructed
    validation.txt      reconstructed vs. manuscript coefficient check
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from src import config as C          # noqa: E402
from src import data, estimators as E, tables as T   # noqa: E402

OUT = os.path.join(HERE, "output")


def emit(lines, buf):
    for ln in lines:
        print(ln)
        buf.append(ln)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    print("Building synthetic CFPS-style four-wave panel (3,850 x 4 = 15,400) ...")
    df = data.build_panel()
    assert len(df) == C.N_OBS, (len(df), C.N_OBS)
    print(f"  women = {df['wid'].nunique():,}, obs = {len(df):,}\n")

    buf = []
    desc = E.descriptive(df)
    base = E.baseline_table(df)
    sens = E.sensitivity_table(df)
    ev = E.event_study(df)
    rob = E.robustness(df)
    robx = E.robustness_extra(df)
    pw = E.pathway(df)
    pr = E.path_regressions(df)
    subs, diffs = E.heterogeneity(df)
    ser = E.serial_decomposition(df)
    th = E.hansen_threshold(df, n_boot=200 if args.fast else 1000)
    dg = E.digital_green(df)
    tu = E.time_use(df)

    emit(T.t1(desc), buf)
    emit(T.t3(base), buf)
    emit(T.t4(ev), buf)
    emit(T.t6(rob, robx), buf)
    emit(T.t9(pw), buf)
    emit(T.t10(pr), buf)
    emit(T.t11_12(subs, diffs), buf)
    emit(T.t13(ser), buf)
    emit(T.t14_15(th), buf)
    emit(T.t16(dg), buf)
    emit(T.t17(tu), buf)

    with open(os.path.join(OUT, "tables_output.txt"), "w") as f:
        f.write("\n".join(buf) + "\n")
    _validate(base, sens, ev, rob, pw, subs, ser, th, dg, tu, buf)
    print(f"\nWrote results to {OUT}/")


def _validate(base, sens, ev, rob, pw, subs, ser, th, dg, tu, buf):
    checks = []
    for o, (b, s, st) in base.items():
        checks.append((f"baseline/{o}", b, C.BASELINE[o][0]))
    for model in ("Model1", "Model2", "Model3"):
        for o in C.OUTCOMES:
            checks.append((f"{model}/{o}", sens[model][o][0],
                           C.SENSITIVITY[model][o][0]))
    for o, tmap in C.EVENT_STUDY.items():
        for k, (tb, _, _) in tmap.items():
            checks.append((f"event/{o}/D{k}", ev[o][k][0], tb))
    for k, kv in (("PSM", "PSM_DID"), ("ExclMigrant", "ExclMigrant"),
                  ("SunAbraham", "SunAbraham")):
        checks.append((f"robust/{k}", rob[k][0], C.ROBUST_DI[kv][0]))
    for k in ("LowIncome", "HighIncome", "LowEdu", "HighEdu",
              "Mountain", "Plain"):
        checks.append((f"hetero/{k}", subs[k][0], C.HETERO[k][0]))
    checks.append(("serial/direct", ser["direct"][0], C.SERIAL["direct"][0]))
    checks.append(("serial/indirect", ser["indirect"][0], C.SERIAL["indirect"][0]))
    checks.append(("pathway/step1", pw["step1"][0], C.PATHWAY["step1_ce"][0]))
    checks.append(("threshold/b1", th["b1"], C.THRESHOLD["b1"][0]))
    checks.append(("threshold/b2", th["b2"], C.THRESHOLD["b2"][0]))
    for k in ("EnergyLabor", "AgriLabor", "CareLabor", "LeisureTime"):
        checks.append((f"timeuse/{k}", tu[k][0], C.TIME_USE[k][0]))

    lines = ["", "=" * 78, "VALIDATION: reconstructed vs. manuscript", "=" * 78,
             f"{'quantity':<28}{'recon.':>12}{'paper':>12}{'|diff|':>10}"]
    worst = 0.0
    for name, got, tgt in checks:
        d_ = abs(got - tgt)
        worst = max(worst, d_)
        lines.append(f"{name:<28}{got:>12.4f}{tgt:>12.4f}{d_:>10.5f}")
    lines += [f"\nmax |diff| across {len(checks)} checks: {worst:.5f}", "=" * 78]
    for ln in lines:
        print(ln)
        buf.append(ln)
    with open(os.path.join(OUT, "validation.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
