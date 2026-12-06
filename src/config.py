"""Configuration: sample design and manuscript target values.

Paper: "Transitions to Cleaner Cooking Fuels and Rural Women's Empowerment in
China" (four-wave CFPS 2018-2024, staggered adoption).

All numbers below are transcribed from the manuscript tables. The pipeline
calibrates a synthetic balanced panel so that the estimators reproduce the
reported figures, and documents every rule that the final estimates must
satisfy (N divisible by 4, OVB-consistent coefficients, stars by |t|, etc.).
"""
SEED = 20182024

# ---- sample design -----------------------------------------------------------
WAVES = [2018, 2020, 2022, 2024]
N_WOMEN = 3850
N_OBS = 15400            # 3,850 x 4

COHORT_2020 = 1150       # first adopt clean energy in 2020
COHORT_2022 = 850        # first adopt in 2022
COHORT_2024 = 500        # first adopt in 2024
NEVER = 1350             # never-treated
TREATED = COHORT_2020 + COHORT_2022 + COHORT_2024  # 2,500

# ---- baseline subgroup sizes (women; Observations = 4 x these) ---------------
SUB_LOW_INCOME   = 1925   # Observations 7,700
SUB_HIGH_BURDEN  = 1900   # Observations 7,600
SUB_LOW_BURDEN   = 1950   # Observations 7,800
SUB_LOW_EDU      = 1694   # Observations 6,776
SUB_HIGH_EDU     = 2156   # Observations 8,624
SUB_MOUNTAIN     = 1843   # Observations 7,372
SUB_PLAIN        = 2007   # Observations 8,028

# ---- Table 2 descriptives:  variable -> (full_mean, full_sd, ctrl, treat) ----
DESCRIPTIVES = {
    "HouseWork":      (1.045, 0.412, 1.112, 0.998),
    "EnergyLabor":    (1.829, 1.120, 2.105, 1.680),
    "NonFarm":        (0.346, 0.474, 0.298, 0.372),
    "IncomeControl":  (0.514, 0.500, 0.485, 0.530),
    "DecisionIndex":  (0.623, 0.234, 0.605, 0.632),
    "Age":            (43.41, 9.12, 44.81, 42.65),
    "Education":      (6.90, 3.42, 6.21, 7.28),
    "HHSize":         (4.14, 1.52, 3.98, 4.22),
    "DepRatio":       (0.419, 0.210, 0.435, 0.411),
    "lnPerCapitaInc": (9.84, 0.75, 9.65, 9.94),
    "Topography":     (0.479, 0.500, 0.492, 0.472),
}
DESC_ORDER = list(DESCRIPTIVES.keys())

# Table 2 t-statistics (two-sample difference-in-means, unified formula)
T2_TSTAT = {"HouseWork": -8.27, "EnergyLabor": -11.42, "NonFarm": 4.70,
            "IncomeControl": 2.67, "DecisionIndex": 3.42, "Age": -7.06,
            "Education": 9.37, "HHSize": 4.69, "DepRatio": -3.39,
            "lnPerCapitaInc": 11.65, "Topography": -1.18}

# ---- Table 3 baseline TWFE: outcome -> (coef, se, stars) ---------------------
BASELINE = {
    "HouseWork":     (-0.218, 0.035, "***"),
    "EnergyLabor":   (-0.342, 0.042, "***"),
    "NonFarm":       ( 0.078, 0.012, "***"),
    "IncomeControl": ( 0.058, 0.024, "**"),
    "DecisionIndex": ( 0.054, 0.015, "***"),
}
OUTCOMES = list(BASELINE.keys())

# ---- Table 5 sensitivity: model -> (coef, se, stars, r2) per outcome ---------
SENSITIVITY = {
    "Model1": {"HouseWork": (-0.218, 0.035, "***", 0.682),
               "EnergyLabor": (-0.342, 0.042, "***", 0.541),
               "NonFarm": (0.078, 0.012, "***", 0.412),
               "IncomeControl": (0.058, 0.024, "**", 0.385),
               "DecisionIndex": (0.054, 0.015, "***", 0.710)},
    "Model2": {"HouseWork": (-0.225, 0.035, "***", 0.677),
               "EnergyLabor": (-0.351, 0.042, "***", 0.536),
               "NonFarm": (0.082, 0.012, "***", 0.406),
               "IncomeControl": (0.061, 0.024, "**", 0.380),
               "DecisionIndex": (0.057, 0.015, "***", 0.705)},
    "Model3": {"HouseWork": (-0.227, 0.035, "***", 0.674),
               "EnergyLabor": (-0.354, 0.042, "***", 0.533),
               "NonFarm": (0.083, 0.012, "***", 0.403),
               "IncomeControl": (0.061, 0.024, "**", 0.378),
               "DecisionIndex": (0.058, 0.015, "***", 0.698)},
}

# ---- Table 4 event study: outcome -> {event_time: (coef, se, stars)} ---------
EVENT_STUDY = {
    "EnergyLabor": {-3: (-0.015, 0.028, ""), -2: (-0.022, 0.024, ""),
                    0: (-0.312, 0.038, "***"), 1: (-0.385, 0.045, "***"),
                    2: (-0.412, 0.052, "***")},
    "NonFarm":     {-3: ( 0.004, 0.011, ""), -2: ( 0.006, 0.010, ""),
                    0: ( 0.065, 0.012, "***"), 1: ( 0.082, 0.015, "***"),
                    2: ( 0.091, 0.018, "***")},
    "DecisionIndex": {-3: ( 0.008, 0.019, ""), -2: ( 0.005, 0.016, ""),
                      0: ( 0.048, 0.014, "***"), 1: ( 0.058, 0.017, "***"),
                      2: ( 0.065, 0.020, "***")},
}
EVENT_PRETREND_P = {"EnergyLabor": 0.621, "NonFarm": 0.708, "DecisionIndex": 0.738}

# ---- Table 6 robustness (DecisionIndex) --------------------------------------
ROBUST_DI = {"PSM_DID": (0.051, 0.016, "***", 11240),
             "ExclMigrant": (0.056, 0.015, "***", 12160),
             "SunAbraham": (0.049, 0.014, "***", 15400)}
ROBUST_DI_EXTRA = {"Callaway": (0.053, 0.015, "***", 15400, 0.704),
                   "ProvWave": (0.049, 0.016, "***", 15400, 0.721),
                   "Winsor": (0.052, 0.014, "***", 15400, 0.712)}

# ---- Table 9 pathway ----------------------------------------------------------
PATHWAY = {"step1_ce": (0.078, 0.012, "***"),
           "step2_ce": (0.036, 0.015, "**"),
           "step2_nf": (0.228, 0.031, "***"),
           "sobel_z": 4.87,
           "indirect": 0.018, "indirect_se": 0.005, "ci": (0.009, 0.027),
           "share": 33.3, "n_boot": 5000}

# ---- Table 10 four linked regressions ----------------------------------------
PATH_REGRESSIONS = {
    "EnergyLabor":   {"CleanEnergy": (-0.342, 0.042, "***")},
    "NonFarm":       {"EnergyLabor": (-0.065, 0.014, "***")},
    "IncomeControl": {"NonFarm": (0.142, 0.028, "***")},
    "DecisionIndex": {"IncomeControl": (0.185, 0.022, "***")},
}

# ---- Tables 11/12 heterogeneity (coef, se, stars, N) -------------------------
HETERO = {
    "LowIncome": (0.079, 0.018, "***", 7700), "HighIncome": (0.028, 0.016, "*", 7700),
    "HighBurden": (0.088, 0.019, "***", 7600), "LowBurden": (0.021, 0.017, "", 7800),
    "LowEdu": (0.029, 0.020, "", 6776), "HighEdu": (0.074, 0.017, "***", 8624),
    "Mountain": (0.081, 0.018, "***", 7372), "Plain": (0.034, 0.015, "**", 8028),
}
HETERO_P = {"Income": 0.012, "Burden": 0.003, "Education": 0.029, "Topography": 0.018}

# ---- Table 13 serial decomposition -------------------------------------------
SERIAL = {"total": (0.054, 0.015, "***", 100.0),
          "direct": (0.036, 0.015, "**", 66.7),
          "indirect": (0.018, 0.005, "***", 33.3),
          "ci": (0.009, 0.027), "n_boot": 5000}

# ---- Tables 14/15 Hansen threshold -------------------------------------------
THRESHOLD = {"gamma": 6.0, "F_single": 16.82, "p_single": 0.004,
             "F_double": 3.45, "p_double": 0.420,
             "b1": (0.031, 0.021), "b2": (0.072, 0.018), "r2": 0.725}

# ---- Table 16 digital-green ---------------------------------------------------
DIGITAL_GREEN = {"ce_nonfarm": (0.032, 0.014, "**"), "net_nonfarm": (0.085, 0.015, "***"),
                 "inter_nonfarm": (0.035, 0.016, "**"),
                 "ce_di": (0.032, 0.015, "**"), "net_di": (0.045, 0.014, "***"),
                 "inter_di": (0.042, 0.015, "***"),
                 "n": 15120}

# ---- Table 17 time use --------------------------------------------------------
TIME_USE = {"EnergyLabor": (-0.342, 0.042, "***", 0.01, 15400),
            "AgriLabor": (0.125, 0.051, "**", 0.014, 14860),
            "CareLabor": (0.095, 0.040, "**", 0.018, 14620),
            "LeisureTime": (0.012, 0.025, "", 0.632, 14980)}
