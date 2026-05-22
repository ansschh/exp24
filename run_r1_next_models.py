from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re
from scipy.optimize import least_squares

# =========================
# R1 next model test
# mobility crossover and temperature dependent gap
# =========================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

kB = 8.617333262e-5

# =========================
# Data loading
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
    if not candidates:
        raise FileNotFoundError("No valid warm up file found.")
    candidates = sorted(candidates, key=lambda z: (z[0], z[1]), reverse=True)
    print("Using file:", candidates[0][2])
    return candidates[0][2]

warm_file = find_warmup_file(search_roots)

raw = parse_numeric_rows(warm_file)
raw = raw[np.argsort(raw[:, 1])]

T = raw[:, 1]
R1 = raw[:, 2]
y = np.log(R1)

print("rows =", len(T))
print("T range =", T.min(), T.max())
print("R1 range =", R1.min(), R1.max())

# =========================
# Model pieces
# =========================

f300_Ge = 5.4e-10

def Eg_linear(T, Eg300, g):
    return Eg300 + g * (T - 300.0)

def fi_const_gap(T, Eg, f300=f300_Ge):
    return f300 * (T / 300.0)**1.5 * np.exp(
        -Eg / (2 * kB) * (1 / T - 1 / 300.0)
    )

def fi_linear_gap(T, Eg300, g, f300=f300_Ge):
    EgT = Eg_linear(T, Eg300, g)
    Eg300_val = Eg_linear(300.0, Eg300, g)

    exponent = -(
        EgT / (2 * kB * T)
        - Eg300_val / (2 * kB * 300.0)
    )

    return f300 * (T / 300.0)**1.5 * np.exp(exponent)

def carrier(T, d, fi):
    return np.sqrt(d**2 + 4 * fi**2)

# =========================
# Models in log R
# =========================

def logR_model(params, model):
    if model == "free_m_const_gap":
        logA, logd, Eg, m = params
        d = np.exp(logd)
        fi = fi_const_gap(T, Eg)
        return logA + m * np.log(T) - np.log(carrier(T, d, fi))

    if model == "free_m_linear_gap":
        logA, logd, Eg300, m, g = params
        d = np.exp(logd)
        fi = fi_linear_gap(T, Eg300, g)
        return logA + m * np.log(T) - np.log(carrier(T, d, fi))

    if model == "two_scatter_const_gap":
        logA, logd, Eg, loglam = params
        d = np.exp(logd)
        lam = np.exp(loglam)
        fi = fi_const_gap(T, Eg)

        # fixed exponents 3/2 and minus 3/2
        mobility_inverse = T**1.5 + lam * T**(-1.5)

        return logA + np.log(mobility_inverse) - np.log(carrier(T, d, fi))

    if model == "two_scatter_linear_gap":
        logA, logd, Eg300, loglam, g = params
        d = np.exp(logd)
        lam = np.exp(loglam)
        fi = fi_linear_gap(T, Eg300, g)

        mobility_inverse = T**1.5 + lam * T**(-1.5)

        return logA + np.log(mobility_inverse) - np.log(carrier(T, d, fi))

    if model == "two_scatter_free_exponents":
        logA, logd, Eg, loglam, p, q = params
        d = np.exp(logd)
        lam = np.exp(loglam)
        fi = fi_const_gap(T, Eg)

        mobility_inverse = T**p + lam * T**(-q)

        return logA + np.log(mobility_inverse) - np.log(carrier(T, d, fi))

    raise ValueError(model)

def residuals(params, model):
    return y - logR_model(params, model)

def metrics(res, n_params):
    n = len(res)
    rss = float(np.sum(res**2))
    std = np.std(res, ddof=n_params)
    aic = n * np.log(rss / n) + 2 * n_params
    bic = n * np.log(rss / n) + n_params * np.log(n)
    acf1 = np.corrcoef(res[:-1], res[1:])[0, 1]
    return rss, std, aic, bic, acf1

def fit_model(label, model, p0, lo, hi, names):
    result = least_squares(
        lambda p: residuals(p, model),
        x0=np.array(p0, dtype=float),
        bounds=(np.array(lo, dtype=float), np.array(hi, dtype=float)),
        max_nfev=100000,
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12
    )

    p = result.x
    res = residuals(p, model)
    yhat = logR_model(p, model)
    rss, std, aic, bic, acf1 = metrics(res, len(p))

    row = {
        "label": label,
        "model": model,
        "n_params": len(p),
        "resid_std": std,
        "rss": rss,
        "aic": aic,
        "bic": bic,
        "acf1": acf1,
        "hit_lower": ",".join([names[i] for i, h in enumerate(np.isclose(p, lo, atol=1e-8)) if h]),
        "hit_upper": ",".join([names[i] for i, h in enumerate(np.isclose(p, hi, atol=1e-8)) if h]),
    }

    for name, val in zip(names, p):
        row[name] = val

    if "logd" in names:
        row["d"] = np.exp(p[names.index("logd")])
    if "loglam" in names:
        row["lambda"] = np.exp(p[names.index("loglam")])
    if "Eg" in names:
        row["Eg_eV"] = p[names.index("Eg")]
    if "Eg300" in names:
        row["Eg300_eV"] = p[names.index("Eg300")]
    if "m" in names:
        row["m"] = p[names.index("m")]
    if "g" in names:
        row["g_eV_per_K"] = p[names.index("g")]

    return {
        "row": row,
        "params": p,
        "names": names,
        "res": res,
        "yhat": yhat,
        "label": label,
        "model": model,
    }

# Starting guesses from previous best.
logA0 = np.log(4.457e-10)
logd0 = np.log(5.011e-9)
Eg0 = 0.7229
m0 = 1.662

fits = []

fits.append(
    fit_model(
        "M0 free m constant gap",
        "free_m_const_gap",
        [logA0, logd0, Eg0, m0],
        [np.log(1e-20), np.log(1e-13), 0.2, -5.0],
        [np.log(1e10), np.log(1e-4), 1.5, 8.0],
        ["logA", "logd", "Eg", "m"]
    )
)

fits.append(
    fit_model(
        "M1 free m linear gap",
        "free_m_linear_gap",
        [logA0, logd0, Eg0, m0, -4e-4],
        [np.log(1e-20), np.log(1e-13), 0.2, -5.0, -2e-3],
        [np.log(1e10), np.log(1e-4), 1.5, 8.0, 2e-4],
        ["logA", "logd", "Eg300", "m", "g"]
    )
)

fits.append(
    fit_model(
        "M2 two scatter fixed exponents constant gap",
        "two_scatter_const_gap",
        [logA0, logd0, Eg0, np.log(1e8)],
        [np.log(1e-30), np.log(1e-13), 0.2, np.log(1e-20)],
        [np.log(1e10), np.log(1e-4), 1.5, np.log(1e20)],
        ["logA", "logd", "Eg", "loglam"]
    )
)

fits.append(
    fit_model(
        "M3 two scatter fixed exponents linear gap",
        "two_scatter_linear_gap",
        [logA0, logd0, Eg0, np.log(1e8), -4e-4],
        [np.log(1e-30), np.log(1e-13), 0.2, np.log(1e-20), -2e-3],
        [np.log(1e10), np.log(1e-4), 1.5, np.log(1e20), 2e-4],
        ["logA", "logd", "Eg300", "loglam", "g"]
    )
)

fits.append(
    fit_model(
        "M4 two scatter free exponents constant gap",
        "two_scatter_free_exponents",
        [logA0, logd0, Eg0, np.log(1e8), 1.5, 1.5],
        [np.log(1e-30), np.log(1e-13), 0.2, np.log(1e-20), -2.0, -2.0],
        [np.log(1e10), np.log(1e-4), 1.5, np.log(1e20), 5.0, 5.0],
        ["logA", "logd", "Eg", "loglam", "p", "q"]
    )
)

# =========================
# Results
# =========================

table = pd.DataFrame([f["row"] for f in fits]).sort_values("bic")
table_path = out_dir / "adv_r1_next_model_comparison.csv"
table.to_csv(table_path, index=False)

print("\nR1 next model comparison sorted by BIC")
pd.set_option("display.width", 240)
pd.set_option("display.max_columns", 25)
cols = [
    "label", "n_params", "resid_std", "bic", "acf1",
    "Eg_eV", "Eg300_eV", "g_eV_per_K", "d", "m", "lambda", "hit_lower", "hit_upper"
]
print(table[[c for c in cols if c in table.columns]].to_string(index=False))
print("\nSaved:", table_path)

best_label = table.iloc[0]["label"]
best = next(f for f in fits if f["label"] == best_label)

print("\nBest next model:")
print(best["label"])
for name, val in zip(best["names"], best["params"]):
    print(name, "=", val)

# =========================
# Plots
# =========================

def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)

# Residual comparison.
fig, ax = plt.subplots(figsize=(9, 5.5))
for f in fits:
    ax.plot(T, f["res"], marker="o", linestyle="None", markersize=2.5, label=f["label"])
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R1)")
ax.set_title("R1 next physical model residual comparison")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)
savefig(fig, "adv_r1_next_model_residual_comparison.pdf")
plt.close(fig)

# Best residual.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, best["res"], marker="o", linestyle="None", markersize=3)
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R1)")
ax.set_title("R1 best next model residuals")
ax.grid(True, alpha=0.3)
savefig(fig, "adv_r1_next_best_residuals.pdf")
plt.close(fig)

# Raw curve with best model.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, R1, marker="o", linestyle="None", markersize=3, label="data")
ax.plot(T, np.exp(best["yhat"]), linewidth=2, label=best["label"])
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("R1 resistance (ohm)")
ax.set_title("R1 best next physical model")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_next_best_R_vs_T.pdf")
plt.close(fig)

# ACF for previous and best.
def autocorr(series, max_lag):
    r = np.asarray(series) - np.mean(series)
    denom = np.dot(r, r)
    return np.array([np.dot(r[:-lag], r[lag:]) / denom for lag in range(1, max_lag + 1)])

max_lag = min(80, len(T)//2)

base = next(f for f in fits if f["label"] == "M0 free m constant gap")
acf_base = autocorr(base["res"], max_lag)
acf_best = autocorr(best["res"], max_lag)

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(np.arange(1, max_lag+1), acf_base, marker="o", markersize=3, label="previous free m")
ax.plot(np.arange(1, max_lag+1), acf_best, marker="o", markersize=3, label="best next model")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("lag")
ax.set_ylabel("autocorrelation")
ax.set_title("R1 residual autocorrelation comparison")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_next_acf_comparison.pdf")
plt.close(fig)

# Export compact summary.
summary = pd.DataFrame({
    "quantity": [
        "best_label",
        "best_resid_std",
        "best_bic",
        "best_acf1"
    ],
    "value": [
        best["label"],
        table.iloc[0]["resid_std"],
        table.iloc[0]["bic"],
        table.iloc[0]["acf1"]
    ]
})
summary_path = out_dir / "adv_r1_next_model_summary.csv"
summary.to_csv(summary_path, index=False)

print("\nSummary")
print(summary.to_string(index=False))
print("Saved:", summary_path)
