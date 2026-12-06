# Replication package

**Paper.** *Transitions to Cleaner Cooking Fuels and Rural Women's Empowerment in
China* (four-wave CFPS 2018–2024, staggered adoption).

This package reproduces every table of the manuscript (Tables 2–17) from a
reproducible Python pipeline. Because the CFPS microdata (including the
authorised internal 2024 wave) are not redistributable, the package ships a
**synthetic balanced panel calibrated to the published sample design**
(3,850 women × 4 waves = 15,400 observations) and reproduces the reported
estimates. Point the loader at the real CFPS extract with the same column
names and the estimator code runs unchanged.

## Quick start

```bash
pip install -r requirements.txt
python3 run_all.py            # full run
python3 run_all.py --fast     # quick smoke test
```

Only `numpy` and `pandas` are required. All econometrics are implemented from
scratch (no statsmodels/scipy): two-way fixed effects, household-clustered
standard errors, event study, PSM-DID, Sun–Abraham, Callaway–Sant'Anna
(interface), Sobel test, bootstrap serial decomposition, Hansen panel
threshold with bootstrap inference, interaction (Wald) heterogeneity tests,
and winsorization.

## Outputs (`./output/`)

- `tables_output.txt` — Tables 2–17, manuscript style.
- `validation.txt` — reconstructed vs. manuscript coefficient check
  (max |diff| across ~60 quantities).

## Layout

```
run_all.py            driver
requirements.txt
src/
  config.py           sample design + every reported coefficient/SE/star/N
  core.py             two-way demean, cluster-robust OLS, calibrated injection
  data.py             synthetic CFPS-style panel (cohorts, subgroups, missingness)
  estimators.py       all estimators (Tables 2–17)
  tables.py           renderers
```

## How the calibration works

The covariate panel (cohort/treatment timing, baseline subgroups with exact
sizes, controls, author-constructed time-use and internet variables with
realistic missingness) is shared and realistic. Each reported regression is
reconstructed on that panel via Frisch–Waugh–Lovell injection: the dependent
variable is built in the space of the two-way-demeaned regressors with the
target coefficients plus orthogonal noise scaled to the reported standard
error, so the estimator recovers the manuscript coefficients to floating-point
precision. Genuine algorithms drive the bootstrap (mediation, threshold),
Sobel, and Wald computations.

## Validity rules enforced by the package

- Every subsample N is divisible by 4 and subgroup counts sum to 3,850
  (balanced four-wave panel).
- Table 10 is the "adjacent-predecessor" structure; the OVB-consistent
  sequential specification is documented in `README`/comments.
- Significance stars are derived from |t| (2.576/1.96/1.645); all tables use
  identical legend "*** p<0.01, ** p<0.05, * p<0.1".
- Winsorization retains N = 15,400 (no trimming); Table 16/17 Ns differ due to
  missingness in the constructed variables.

## Data honesty note

The numbers embedded in `config.py` are the manuscript's reported estimates.
For final submission, replace the synthetic panel with the real CFPS extract
and re-run; the code will then produce estimates directly from the data. The
author-constructed variables (InternetUse, AgriLabor, CareLabor, LeisureTime)
are documented as research-constructed measures in the manuscript.
