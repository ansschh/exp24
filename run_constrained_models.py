from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re

try:
    from scipy.optimize import least_squares
except ImportError:
    raise ImportError("scipy is required. Run: pip install scipy")

# =========================
# Paths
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
        raise FileNotFoundError("No valid warm up data file found.")

    candidates = sorted(candidates, key=lambda z: (z[0], z[1]), reverse=True)

    print("Candidate files:")
    for score, rows, p in candidates[:6]:
        print(score, rows, p)

    print("\nUsing:", candidates[0][2])
    return candidates[0][2]


warm_file = find_warmup_file(search_roots)
raw = parse_numeric_rows(warm_file)

# Use time order for lag models.
raw = raw[np.argsort(raw[:, 0])]

time = raw[:, 0]
T = raw[:, 1]
R4 = raw[:, 5]
y = np.log(R4)

dTdt = np.gradient(T, time)

print("\nData check")
print("rows =", len(raw))
print("T range =", T.min(), T.max())
print("time range =", time.min(), time.max())
print("median dt =", np.median(np.diff(time)))
print("median dTdt =", np.median(dTdt))

# =========================
# Helpers
# =========================

def acf1(res):
    r = np.asarray(res, dtype=float)
    r = r - np.mean(r)
    return np.corrcoef(r[:-1], r[1:])[0, 1]


def metrics(res, n_params):
    n = len(res)
    rss = float(np.sum(res**2))
    aic = n * np.log(rss / n) + 2 * n_params
    bic = n * np.log(rss / n) + n_params * np.log(n)
    return rss, np.std(res, ddof=n_params), aic, bic, acf1(res)


def fit_linear_design(name, cols, col_names):
    X = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    res = y - yhat
    rss, std, aic, bic, acf = metrics(res, len(beta))

    B = beta[col_names.index("B")] if "B" in col_names else np.nan
    Eg = 2 * kB * B if np.isfinite(B) else np.nan

    return {
        "name": name,
        "kind": "linear",
        "param_names": col_names,
        "params": beta,
        "yhat": yhat,
        "res": res,
        "rss": rss,
        "std": std,
        "aic": aic,
        "bic": bic,
        "acf1": acf,
        "Eg_eV": Eg,
        "deltaT": np.nan,
        "tau": np.nan,
    }


# Baseline initial guesses.
base = fit_linear_design(
    "M0 baseline",
    [np.ones_like(T), 1 / T],
    ["A", "B"]
)

pref = fit_linear_design(
    "M1 prefactor",
    [np.ones_like(T), 1 / T, np.log(T)],
    ["A", "B", "C"]
)

print("\nBaseline check")
print("M0 B =", base["params"][1], "Eg =", base["Eg_eV"])
print("M1 B =", pref["params"][1], "Eg =", pref["Eg_eV"])

# =========================
# Nonlinear constrained models
# =========================

def model_y(params, model_type):
    if model_type == "offset_only":
        A, B, deltaT = params
        tau = 0.0
        C = 0.0

    elif model_type == "lag_only":
        A, B, tau = params
        deltaT = 0.0
        C = 0.0

    elif model_type == "offset_lag_only":
        A, B, deltaT, tau = params
        C = 0.0

    elif model_type == "pref_offset":
        A, B, C, deltaT = params
        tau = 0.0

    elif model_type == "pref_lag":
        A, B, C, tau = params
        deltaT = 0.0

    elif model_type == "pref_offset_lag":
        A, B, C, deltaT, tau = params

    else:
        raise ValueError(model_type)

    Ts = T + deltaT - tau * dTdt

    if np.any(Ts <= 0):
        return np.full_like(T, 1e100)

    return A + B / Ts + C * np.log(Ts)


def residual_func(params, model_type):
    pred = model_y(params, model_type)
    return y - pred


def fit_constrained(name, model_type, p0, lower, upper):
    result = least_squares(
        residual_func,
        x0=np.array(p0, dtype=float),
        bounds=(np.array(lower, dtype=float), np.array(upper, dtype=float)),
        args=(model_type,),
        max_nfev=20000,
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12
    )

    params = result.x
    yhat = model_y(params, model_type)
    res = y - yhat
    rss, std, aic, bic, acf = metrics(res, len(params))

    # Parameter names.
    if model_type == "offset_only":
        names = ["A", "B", "deltaT"]
        deltaT = params[2]
        tau = np.nan
    elif model_type == "lag_only":
        names = ["A", "B", "tau"]
        deltaT = np.nan
        tau = params[2]
    elif model_type == "offset_lag_only":
        names = ["A", "B", "deltaT", "tau"]
        deltaT = params[2]
        tau = params[3]
    elif model_type == "pref_offset":
        names = ["A", "B", "C", "deltaT"]
        deltaT = params[3]
        tau = np.nan
    elif model_type == "pref_lag":
        names = ["A", "B", "C", "tau"]
        deltaT = np.nan
        tau = params[3]
    elif model_type == "pref_offset_lag":
        names = ["A", "B", "C", "deltaT", "tau"]
        deltaT = params[3]
        tau = params[4]

    B = params[names.index("B")]
    Eg = 2 * kB * B

    return {
        "name": name,
        "kind": model_type,
        "param_names": names,
        "params": params,
        "yhat": yhat,
        "res": res,
        "rss": rss,
        "std": std,
        "aic": aic,
        "bic": bic,
        "acf1": acf,
        "Eg_eV": Eg,
        "deltaT": deltaT,
        "tau": tau,
        "hit_lower": np.isclose(params, lower, rtol=0, atol=1e-8),
        "hit_upper": np.isclose(params, upper, rtol=0, atol=1e-8),
    }


A0, B0 = base["params"]
Ap, Bp, Cp = pref["params"]

fits = [base, pref]

# Bounds use plausible apparatus values.
# deltaT is limited to plus or minus 3 K.
# tau is forced positive and limited to 300 s.
# B is forced positive.
fits.append(
    fit_constrained(
        "C1 offset only bounded",
        "offset_only",
        [A0, B0, 0.0],
        [-100, 1000, -3.0],
        [100, 10000, 3.0]
    )
)

fits.append(
    fit_constrained(
        "C2 lag only bounded",
        "lag_only",
        [A0, B0, 20.0],
        [-100, 1000, 0.0],
        [100, 10000, 300.0]
    )
)

fits.append(
    fit_constrained(
        "C3 offset plus lag bounded",
        "offset_lag_only",
        [A0, B0, 0.0, 20.0],
        [-100, 1000, -3.0, 0.0],
        [100, 10000, 3.0, 300.0]
    )
)

fits.append(
    fit_constrained(
        "C4 prefactor plus offset bounded",
        "pref_offset",
        [Ap, Bp, Cp, 0.0],
        [-100, 1000, -20, -3.0],
        [100, 10000, 20, 3.0]
    )
)

fits.append(
    fit_constrained(
        "C5 prefactor plus lag bounded",
        "pref_lag",
        [Ap, Bp, Cp, 20.0],
        [-100, 1000, -20, 0.0],
        [100, 10000, 20, 300.0]
    )
)

fits.append(
    fit_constrained(
        "C6 prefactor plus offset plus lag bounded",
        "pref_offset_lag",
        [Ap, Bp, Cp, 0.0, 20.0],
        [-100, 1000, -20, -3.0, 0.0],
        [100, 10000, 20, 3.0, 300.0]
    )
)

# =========================
# Results table
# =========================

rows = []

for f in fits:
    row = {
        "model": f["name"],
        "kind": f["kind"],
        "n_params": len(f["params"]),
        "resid_std": f["std"],
        "rss": f["rss"],
        "aic": f["aic"],
        "bic": f["bic"],
        "acf1": f["acf1"],
        "Eg_eV": f["Eg_eV"],
        "deltaT_K": f["deltaT"],
        "tau_s": f["tau"],
    }

    for name, val in zip(f["param_names"], f["params"]):
        row[name] = val

    if "hit_lower" in f:
        row["hit_lower"] = ",".join(
            [n for n, hit in zip(f["param_names"], f["hit_lower"]) if hit]
        )
        row["hit_upper"] = ",".join(
            [n for n, hit in zip(f["param_names"], f["hit_upper"]) if hit]
        )
    else:
        row["hit_lower"] = ""
        row["hit_upper"] = ""

    rows.append(row)

table = pd.DataFrame(rows).sort_values("bic")
table_path = out_dir / "adv_r4_constrained_model_comparison.csv"
table.to_csv(table_path, index=False)

print("\nConstrained model comparison sorted by BIC")
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
cols = ["model", "n_params", "resid_std", "bic", "acf1", "Eg_eV", "deltaT_K", "tau_s", "hit_lower", "hit_upper"]
print(table[cols].to_string(index=False))
print("\nSaved:", table_path)

# =========================
# Plots
# =========================

def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)

best_name = table.iloc[0]["model"]
best = next(f for f in fits if f["name"] == best_name)

# Residual comparison.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, base["res"], marker="o", linestyle="None", markersize=3, label="M0 baseline")
ax.plot(T, pref["res"], marker="o", linestyle="None", markersize=3, label="M1 prefactor")
ax.plot(T, best["res"], marker="o", linestyle="None", markersize=3, label=f"best: {best['name']}")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R4)")
ax.set_title("R4 constrained model residuals")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r4_constrained_residual_comparison.pdf")
plt.close(fig)

# Fit comparison.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(1/T, y, marker="o", linestyle="None", markersize=3, label="data")
ax.plot(1/T, base["yhat"], marker=".", linestyle="None", markersize=3, label="M0 baseline")
ax.plot(1/T, pref["yhat"], marker=".", linestyle="None", markersize=3, label="M1 prefactor")
ax.plot(1/T, best["yhat"], marker=".", linestyle="None", markersize=3, label=f"best: {best['name']}")
ax.set_xlabel("1/T (1/K)")
ax.set_ylabel("ln(R4)")
ax.set_title("R4 constrained model fits")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r4_constrained_fit_comparison.pdf")
plt.close(fig)

# ACF comparison.
def autocorr(series, max_lag):
    r = np.asarray(series) - np.mean(series)
    denom = np.dot(r, r)
    return np.array([np.dot(r[:-lag], r[lag:]) / denom for lag in range(1, max_lag + 1)])

max_lag = min(80, len(T) // 2)
acf_base = autocorr(base["res"], max_lag)
acf_pref = autocorr(pref["res"], max_lag)
acf_best = autocorr(best["res"], max_lag)

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(np.arange(1, max_lag + 1), acf_base, marker="o", markersize=3, label="M0 baseline")
ax.plot(np.arange(1, max_lag + 1), acf_pref, marker="o", markersize=3, label="M1 prefactor")
ax.plot(np.arange(1, max_lag + 1), acf_best, marker="o", markersize=3, label=f"best: {best['name']}")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("lag")
ax.set_ylabel("autocorrelation")
ax.set_title("R4 constrained model autocorrelation")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r4_constrained_acf_comparison.pdf")
plt.close(fig)

print("\nBest constrained model:")
print(best["name"])
print("parameters:")
for name, val in zip(best["param_names"], best["params"]):
    print(name, "=", val)
print("Eg_eV =", best["Eg_eV"])
print("deltaT_K =", best["deltaT"])
print("tau_s =", best["tau"])
