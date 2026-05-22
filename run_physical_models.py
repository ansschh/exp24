from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re

# =========================
# PATHS
# =========================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

kB = 8.617333262e-5

# =========================
# DATA READER
# =========================

def parse_numeric_rows(path: Path, min_cols: int = 7) -> np.ndarray:
    rows = []
    with path.open("r", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            nums = re.findall(
                r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?",
                line
            )
            if len(nums) >= min_cols:
                rows.append([float(x) for x in nums[:min_cols]])
    if not rows:
        raise ValueError(f"No numeric rows found in {path}")
    return np.array(rows, dtype=float)

def find_warmup_file(search_roots):
    candidates = []
    for root in search_roots:
        if not root.exists():
            continue
        for p in root.rglob("*"):
            if not p.is_file() or p.suffix.lower() not in [".dat", ".txt"]:
                continue
            name = p.name.lower()
            score = 0
            if "main" in name:
                score += 5
            if "warm" in name:
                score += 5
            if "final" in name:
                score += 4
            if "noise" in name or "initial" in name:
                score -= 10
            if "cool" in name or "overn" in name:
                score -= 10
            try:
                arr = parse_numeric_rows(p)
                if arr.shape[0] >= 50:
                    candidates.append((score, arr.shape[0], p))
            except Exception:
                pass
    candidates = sorted(candidates, key=lambda z: (z[0], z[1]), reverse=True)
    if not candidates:
        raise FileNotFoundError("No valid warm up data file found.")
    print("Using:", candidates[0][2])
    return candidates[0][2]

warm_file = find_warmup_file(search_roots)
raw = parse_numeric_rows(warm_file)
raw = raw[np.argsort(raw[:, 1])]

time = raw[:, 0]
T = raw[:, 1]
R4 = raw[:, 5]

x = 1 / T
y = np.log(R4)

# Derivative dT/dt, with protection against sorted by T not time.
# The warm up data are monotonic enough that sorting by time is better for dT/dt.
raw_time = raw[np.argsort(raw[:, 0])]
time_t = raw_time[:, 0]
T_t = raw_time[:, 1]
R4_t = raw_time[:, 5]
y_t = np.log(R4_t)

dTdt_t = np.gradient(T_t, time_t)

# Use time sorted arrays for all model tests involving dTdt.
T_model = T_t
time_model = time_t
y_model = y_t
dTdt = dTdt_t

# =========================
# MODEL FITTING
# =========================

def design_matrix(T, dTdt, terms):
    cols = []
    names = []
    for term in terms:
        if term == "1":
            cols.append(np.ones_like(T))
            names.append("A")
        elif term == "1/T":
            cols.append(1 / T)
            names.append("B_over_T")
        elif term == "lnT":
            cols.append(np.log(T))
            names.append("C_lnT")
        elif term == "1/T2":
            cols.append(1 / T**2)
            names.append("D_over_T2")
        elif term == "dTdt/T2":
            cols.append(dTdt / T**2)
            names.append("H_dTdt_over_T2")
        elif term == "T":
            cols.append(T)
            names.append("G_T")
        else:
            raise ValueError(term)
    return np.column_stack(cols), names

def fit_linear_model(name, terms):
    X, param_names = design_matrix(T_model, dTdt, terms)
    beta, residual_sum, rank, svals = np.linalg.lstsq(X, y_model, rcond=None)
    yhat = X @ beta
    res = y_model - yhat
    n = len(y_model)
    p = len(beta)
    rss = float(np.sum(res**2))
    sigma2 = rss / (n - p)
    cov = sigma2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    aic = n * np.log(rss / n) + 2 * p
    bic = n * np.log(rss / n) + p * np.log(n)
    acf1 = np.corrcoef(res[:-1], res[1:])[0, 1]
    Eg = 2 * kB * beta[param_names.index("B_over_T")] if "B_over_T" in param_names else np.nan

    # Interpret thermal offset and lag if terms are present.
    B = beta[param_names.index("B_over_T")] if "B_over_T" in param_names else np.nan

    deltaT_const = np.nan
    if "D_over_T2" in param_names and np.isfinite(B):
        D = beta[param_names.index("D_over_T2")]
        deltaT_const = -D / B

    tau = np.nan
    if "H_dTdt_over_T2" in param_names and np.isfinite(B):
        H = beta[param_names.index("H_dTdt_over_T2")]
        tau = H / B

    return {
        "name": name,
        "terms": terms,
        "param_names": param_names,
        "beta": beta,
        "se": se,
        "yhat": yhat,
        "res": res,
        "rss": rss,
        "resid_std": np.std(res, ddof=p),
        "aic": aic,
        "bic": bic,
        "acf1": acf1,
        "Eg_eV": Eg,
        "deltaT_const_K": deltaT_const,
        "tau_s": tau,
        "n_params": p
    }

models = [
    fit_linear_model("M0_base_A_plus_B_over_T", ["1", "1/T"]),
    fit_linear_model("M1_prefactor_A_B_over_T_C_lnT", ["1", "1/T", "lnT"]),
    fit_linear_model("M2_temp_offset_A_B_over_T_D_over_T2", ["1", "1/T", "1/T2"]),
    fit_linear_model("M3_thermal_lag_A_B_over_T_H_dTdt_over_T2", ["1", "1/T", "dTdt/T2"]),
    fit_linear_model("M4_combined_prefactor_offset_lag", ["1", "1/T", "lnT", "1/T2", "dTdt/T2"]),
    fit_linear_model("M5_prefactor_gapcurv_lag", ["1", "1/T", "lnT", "T", "dTdt/T2"]),
]

rows = []
for m in models:
    row = {
        "model": m["name"],
        "n_params": m["n_params"],
        "rss": m["rss"],
        "resid_std": m["resid_std"],
        "aic": m["aic"],
        "bic": m["bic"],
        "acf_lag1": m["acf1"],
        "Eg_eV": m["Eg_eV"],
        "deltaT_const_K": m["deltaT_const_K"],
        "tau_s": m["tau_s"],
    }
    for pname, val, err in zip(m["param_names"], m["beta"], m["se"]):
        row[pname] = val
        row[pname + "_se"] = err
    rows.append(row)

summary = pd.DataFrame(rows).sort_values("bic")
summary_path = out_dir / "adv_r4_physical_model_comparison.csv"
summary.to_csv(summary_path, index=False)

print("\nModel comparison sorted by BIC:")
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
print(summary[["model", "n_params", "resid_std", "aic", "bic", "acf_lag1", "Eg_eV", "deltaT_const_K", "tau_s"]])
print("\nSaved:", summary_path)

# =========================
# PLOTS
# =========================

best = models[[m["name"] for m in models].index(summary.iloc[0]["model"])]
base = models[0]

def savefig(fig, name):
    path = out_dir / name
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)

# Residual comparison, base vs best.
fig, ax = plt.subplots(figsize=(7, 4.8))
ax.plot(T_model, base["res"], marker="o", linestyle="None", markersize=3, label="base")
ax.plot(T_model, best["res"], marker="o", linestyle="None", markersize=3, label="best")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R4)")
ax.set_title("R4 residual comparison")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r4_residual_comparison_base_vs_best.pdf")
plt.close(fig)

# Fit comparison in lnR vs 1/T.
fig, ax = plt.subplots(figsize=(7, 4.8))
ax.plot(1/T_model, y_model, marker="o", linestyle="None", markersize=3, label="data")
ax.plot(1/T_model, base["yhat"], linestyle="None", marker=".", markersize=3, label="base fit")
ax.plot(1/T_model, best["yhat"], linestyle="None", marker=".", markersize=3, label="best physical fit")
ax.set_xlabel("1/T (1/K)")
ax.set_ylabel("ln(R4)")
ax.set_title("R4 model comparison")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r4_fit_comparison_base_vs_best.pdf")
plt.close(fig)

# Autocorrelation comparison.
def autocorr(series, max_lag):
    s = np.asarray(series) - np.mean(series)
    denom = np.dot(s, s)
    return np.array([np.dot(s[:-lag], s[lag:]) / denom for lag in range(1, max_lag + 1)])

max_lag = min(80, len(y_model)//2)
acf_base = autocorr(base["res"], max_lag)
acf_best = autocorr(best["res"], max_lag)

fig, ax = plt.subplots(figsize=(7, 4.8))
ax.plot(np.arange(1, max_lag + 1), acf_base, marker="o", markersize=3, label="base")
ax.plot(np.arange(1, max_lag + 1), acf_best, marker="o", markersize=3, label="best")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("lag")
ax.set_ylabel("autocorrelation")
ax.set_title("R4 residual autocorrelation comparison")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r4_acf_comparison_base_vs_best.pdf")
plt.close(fig)

# Parameter table for best model.
best_param_table = pd.DataFrame({
    "parameter": best["param_names"],
    "value": best["beta"],
    "standard_error": best["se"]
})
best_param_path = out_dir / "adv_r4_best_model_parameters.csv"
best_param_table.to_csv(best_param_path, index=False)

print("\nBest model:", best["name"])
print(best_param_table)
print("\nBest model physical interpretations:")
print("Eg_eV =", best["Eg_eV"])
print("deltaT_const_K =", best["deltaT_const_K"])
print("tau_s =", best["tau_s"])
print("\nSaved:", best_param_path)
