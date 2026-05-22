from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re
from scipy.optimize import least_squares

# =========================================
# R1 unequal electron and hole mobility test
# =========================================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

kB = 8.617333262e-5
f300_Ge = 5.4e-10

# =========================================
# Data loading
# =========================================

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
            if not p.is_file():
                continue

            if p.suffix.lower() not in [".dat", ".txt"]:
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

    print("Using file:")
    print(candidates[0][2])

    return candidates[0][2]


warm_file = find_warmup_file(search_roots)
raw = parse_numeric_rows(warm_file)
raw = raw[np.argsort(raw[:, 1])]

T = raw[:, 1]
R1 = raw[:, 2]
logR = np.log(R1)

print("rows =", len(T))
print("T range =", T.min(), T.max())
print("R1 range =", R1.min(), R1.max())

# =========================================
# Physical model pieces
# =========================================

def fi_fraction(T, Eg, f300=f300_Ge):
    return f300 * (T / 300.0)**1.5 * np.exp(
        -Eg / (2 * kB) * (1 / T - 1 / 300.0)
    )


def carrier_np(T, d, Eg):
    fi = fi_fraction(T, Eg)
    s = np.sqrt(d**2 + 4 * fi**2)

    n = (d + s) / 2
    p = (-d + s) / 2

    return n, p, fi, s


def logR_equal_mobility(params):
    logA, logd, Eg, m = params

    d = np.exp(logd)
    n, p, fi, s = carrier_np(T, d, Eg)

    return logA + m * np.log(T) - np.log(n + p)


def logR_unequal_mobility(params):
    logA, logd, Eg, m, logeta = params

    d = np.exp(logd)
    eta = np.exp(logeta)

    n, p, fi, s = carrier_np(T, d, Eg)

    conductivity_factor = n + eta * p

    return logA + m * np.log(T) - np.log(conductivity_factor)


def logR_unequal_mobility_plus_residual_poly(params):
    # This is not final physics. It is only a diagnostic to see
    # whether a tiny smooth leftover shape is being absorbed by a
    # low order correction in temperature.
    logA, logd, Eg, m, logeta, q2 = params

    d = np.exp(logd)
    eta = np.exp(logeta)

    n, p, fi, s = carrier_np(T, d, Eg)

    conductivity_factor = n + eta * p

    z = (T - 320.0) / 100.0

    return logA + m * np.log(T) - np.log(conductivity_factor) + q2 * z**2


def metrics(res, n_params):
    n = len(res)
    rss = float(np.sum(res**2))
    std = np.std(res, ddof=n_params)
    aic = n * np.log(rss / n) + 2 * n_params
    bic = n * np.log(rss / n) + n_params * np.log(n)
    acf1 = np.corrcoef(res[:-1], res[1:])[0, 1]

    return rss, std, aic, bic, acf1


def fit_model(label, func, p0, lower, upper, names):
    result = least_squares(
        lambda par: logR - func(par),
        np.array(p0, dtype=float),
        bounds=(np.array(lower, dtype=float), np.array(upper, dtype=float)),
        max_nfev=100000,
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12
    )

    par = result.x
    yhat = func(par)
    res = logR - yhat

    rss, std, aic, bic, acf1 = metrics(res, len(par))

    row = {
        "model": label,
        "n_params": len(par),
        "resid_std": std,
        "rss": rss,
        "aic": aic,
        "bic": bic,
        "acf1": acf1,
        "hit_lower": ",".join([names[i] for i, h in enumerate(np.isclose(par, lower, atol=1e-8)) if h]),
        "hit_upper": ",".join([names[i] for i, h in enumerate(np.isclose(par, upper, atol=1e-8)) if h]),
    }

    for name, val in zip(names, par):
        row[name] = val

    if "logd" in names:
        row["d"] = np.exp(par[names.index("logd")])
    if "logeta" in names:
        row["eta"] = np.exp(par[names.index("logeta")])
    if "Eg" in names:
        row["Eg_eV"] = par[names.index("Eg")]
    if "m" in names:
        row["m"] = par[names.index("m")]

    return {
        "label": label,
        "func": func,
        "params": par,
        "names": names,
        "yhat": yhat,
        "res": res,
        "row": row,
    }


# Previous best starting values.
logA0 = np.log(4.46e-10)
logd0 = np.log(5.01e-9)
Eg0 = 0.7229
m0 = 1.662

fits = []

fits.append(
    fit_model(
        "M0 equal mobility",
        logR_equal_mobility,
        [logA0, logd0, Eg0, m0],
        [np.log(1e-20), np.log(1e-13), 0.2, -5.0],
        [np.log(1e10), np.log(1e-4), 1.5, 8.0],
        ["logA", "logd", "Eg", "m"]
    )
)

fits.append(
    fit_model(
        "M1 unequal electron hole mobility",
        logR_unequal_mobility,
        [logA0, logd0, Eg0, m0, np.log(0.5)],
        [np.log(1e-20), np.log(1e-13), 0.2, -5.0, np.log(0.02)],
        [np.log(1e10), np.log(1e-4), 1.5, 8.0, np.log(20.0)],
        ["logA", "logd", "Eg", "m", "logeta"]
    )
)

fits.append(
    fit_model(
        "M2 unequal mobility plus tiny quadratic diagnostic",
        logR_unequal_mobility_plus_residual_poly,
        [logA0, logd0, Eg0, m0, np.log(0.5), 0.0],
        [np.log(1e-20), np.log(1e-13), 0.2, -5.0, np.log(0.02), -0.05],
        [np.log(1e10), np.log(1e-4), 1.5, 8.0, np.log(20.0), 0.05],
        ["logA", "logd", "Eg", "m", "logeta", "q2"]
    )
)

# =========================================
# Results
# =========================================

table = pd.DataFrame([f["row"] for f in fits]).sort_values("bic")

table_path = out_dir / "adv_r1_mobility_ratio_model_comparison.csv"
table.to_csv(table_path, index=False)

print("\nR1 mobility ratio model comparison sorted by BIC")
pd.set_option("display.width", 240)
pd.set_option("display.max_columns", 25)
cols = [
    "model", "n_params", "resid_std", "bic", "acf1",
    "Eg_eV", "d", "m", "eta", "q2", "hit_lower", "hit_upper"
]
print(table[[c for c in cols if c in table.columns]].to_string(index=False))
print("\nSaved:", table_path)

best_label = table.iloc[0]["model"]
best = next(f for f in fits if f["label"] == best_label)

print("\nBest model:")
print(best["label"])
for name, val in zip(best["names"], best["params"]):
    if name in ["logA", "logd", "logeta"]:
        print(name, "=", val, "exp =", np.exp(val))
    else:
        print(name, "=", val)

# =========================================
# Crossover information
# =========================================

if "logd" in best["names"] and "Eg" in best["names"]:
    d_best = np.exp(best["params"][best["names"].index("logd")])
    Eg_best = best["params"][best["names"].index("Eg")]
    Tline = np.linspace(T.min(), T.max(), 500)
    n_line, p_line, fi_line, s_line = carrier_np(Tline, d_best, Eg_best)

    idx = np.argmin(np.abs(2 * fi_line - d_best))
    T_cross = Tline[idx]

    print("\nCrossover estimate")
    print("T where 2 fi = d:", T_cross, "K")

# =========================================
# Plots
# =========================================

def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, R1, marker="o", linestyle="None", markersize=3, label="data")

for f in fits:
    ax.plot(T, np.exp(f["yhat"]), linewidth=1.7, label=f["label"])

ax.set_xlabel("Temperature (K)")
ax.set_ylabel("R1 resistance (ohm)")
ax.set_title("R1 equal versus unequal mobility model")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

savefig(fig, "adv_r1_mobility_ratio_R_vs_T.pdf")
plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 5))

for f in fits:
    ax.plot(T, f["res"], marker="o", linestyle="None", markersize=3, label=f["label"])

ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R1)")
ax.set_title("R1 mobility ratio residuals")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8)

savefig(fig, "adv_r1_mobility_ratio_residuals.pdf")
plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 5))

ax.plot(T, fits[0]["res"], marker="o", linestyle="None", markersize=3, label="equal mobility")
ax.plot(T, best["res"], marker="o", linestyle="None", markersize=3, label=f"best: {best['label']}")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R1)")
ax.set_title("R1 residual improvement from mobility ratio")
ax.grid(True, alpha=0.3)
ax.legend()

savefig(fig, "adv_r1_mobility_ratio_best_residual_comparison.pdf")
plt.close(fig)

# Autocorrelation comparison.
def autocorr(series, max_lag):
    r = np.asarray(series) - np.mean(series)
    denom = np.dot(r, r)
    return np.array([np.dot(r[:-lag], r[lag:]) / denom for lag in range(1, max_lag + 1)])

max_lag = min(80, len(T)//2)

acf0 = autocorr(fits[0]["res"], max_lag)
acfb = autocorr(best["res"], max_lag)

fig, ax = plt.subplots(figsize=(8, 5))

ax.plot(np.arange(1, max_lag+1), acf0, marker="o", markersize=3, label="equal mobility")
ax.plot(np.arange(1, max_lag+1), acfb, marker="o", markersize=3, label=f"best: {best['label']}")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("lag")
ax.set_ylabel("autocorrelation")
ax.set_title("R1 residual autocorrelation after mobility ratio test")
ax.grid(True, alpha=0.3)
ax.legend()

savefig(fig, "adv_r1_mobility_ratio_acf.pdf")
plt.close(fig)

# Carrier contribution plot for best physical mobility ratio model if present.
mob_fit = next((f for f in fits if f["label"] == "M1 unequal electron hole mobility"), None)

if mob_fit is not None:
    p = mob_fit["params"]
    logA, logd, Eg, m, logeta = p
    d = np.exp(logd)
    eta = np.exp(logeta)

    Tline = np.linspace(T.min(), T.max(), 500)
    n_line, p_line, fi_line, s_line = carrier_np(Tline, d, Eg)

    majority_part = n_line
    minority_part = eta * p_line

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.semilogy(Tline, majority_part, label="majority contribution n")
    ax.semilogy(Tline, minority_part, label="weighted minority contribution eta p")
    ax.semilogy(Tline, majority_part + minority_part, label="total")
    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel("conductivity carrier factor")
    ax.set_title("R1 electron and hole contribution test")
    ax.grid(True, alpha=0.3)
    ax.legend()

    savefig(fig, "adv_r1_mobility_ratio_carrier_contributions.pdf")
    plt.close(fig)

# =========================================
# Export summary
# =========================================

summary = pd.DataFrame({
    "quantity": [
        "best_model",
        "best_resid_std",
        "best_bic",
        "best_acf1"
    ],
    "value": [
        best["label"],
        table.iloc[0]["resid_std"],
        table.iloc[0]["bic"],
        table.iloc[0]["acf1"],
    ]
})

summary_path = out_dir / "adv_r1_mobility_ratio_summary.csv"
summary.to_csv(summary_path, index=False)

print("\nSummary")
print(summary.to_string(index=False))
print("\nSaved:", summary_path)
