from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re
from scipy.optimize import least_squares

# =========================================
# Numerical simulation suite
# =========================================
# Goals:
# 1. R4: If true data follow the prefactor model, does M0 create the same
#    biased apparent Eg and structured residuals?
# 2. R1: If true data follow unequal electron hole mobility, does the fit
#    recover eta and reject equal mobility?
# 3. Thermal lag: how large would first order lag need to be to create
#    visible residuals?
# =========================================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

N_SIM = 250
BLOCK_LEN = 15
SEED = 2406

rng = np.random.default_rng(SEED)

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

time = raw[:, 0]
T = raw[:, 1]
R1 = raw[:, 2]
R4 = raw[:, 5]

lnR1 = np.log(R1)
lnR4 = np.log(R4)

dTdt = np.gradient(T, time)

print("rows =", len(T))
print("T range =", T.min(), T.max())

# =========================================
# Generic helpers
# =========================================

def metrics(res, n_params):
    n = len(res)
    rss = float(np.sum(res**2))
    std = np.std(res, ddof=n_params)
    aic = n * np.log(rss / n) + 2 * n_params
    bic = n * np.log(rss / n) + n_params * np.log(n)
    acf1 = np.corrcoef(res[:-1], res[1:])[0, 1]
    return rss, std, aic, bic, acf1


def moving_block_sample(residuals, block_len, rng):
    r = np.asarray(residuals, dtype=float)
    n = len(r)
    starts = rng.integers(0, n - block_len + 1, size=int(np.ceil(n / block_len)))
    idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
    sample = r[idx]
    sample = sample - np.mean(sample)
    return sample


def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)


def autocorr(series, max_lag):
    r = np.asarray(series, dtype=float)
    r = r - np.mean(r)
    denom = np.dot(r, r)
    return np.array([np.dot(r[:-lag], r[lag:]) / denom for lag in range(1, max_lag + 1)])


# =========================================
# R4 models
# =========================================

def fit_r4_M0(y):
    X = np.column_stack([np.ones_like(T), 1/T])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    res = y - yhat
    rss, std, aic, bic, acf = metrics(res, 2)
    A, B = beta
    return {
        "A": A,
        "B": B,
        "Eg": 2 * kB * B,
        "res": res,
        "std": std,
        "bic": bic,
        "acf1": acf,
        "yhat": yhat,
    }


def fit_r4_M1(y):
    X = np.column_stack([np.ones_like(T), 1/T, np.log(T)])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    res = y - yhat
    rss, std, aic, bic, acf = metrics(res, 3)
    A, B, C = beta
    return {
        "A": A,
        "B": B,
        "C": C,
        "Eg": 2 * kB * B,
        "res": res,
        "std": std,
        "bic": bic,
        "acf1": acf,
        "yhat": yhat,
    }


r4_M0_real = fit_r4_M0(lnR4)
r4_M1_real = fit_r4_M1(lnR4)

print("\nR4 real fits")
print("M0 Eg =", r4_M0_real["Eg"], "std =", r4_M0_real["std"], "acf1 =", r4_M0_real["acf1"])
print("M1 Eg =", r4_M1_real["Eg"], "C =", r4_M1_real["C"], "std =", r4_M1_real["std"], "acf1 =", r4_M1_real["acf1"])

# The synthetic truth for R4 is the physical prefactor model M1.
r4_truth_y = r4_M1_real["yhat"]
r4_noise_source = r4_M1_real["res"]

# =========================================
# R1 unequal mobility models
# =========================================

def fi_fraction(Tvals, Eg, f300=f300_Ge):
    return f300 * (Tvals / 300.0)**1.5 * np.exp(
        -Eg / (2 * kB) * (1 / Tvals - 1 / 300.0)
    )


def carrier_np(Tvals, d, Eg):
    fi = fi_fraction(Tvals, Eg)
    s = np.sqrt(d**2 + 4 * fi**2)
    n = (d + s) / 2
    p = (-d + s) / 2
    return n, p


def logR1_model_equal(params, Tvals=T):
    logA, logd, Eg, m = params
    d = np.exp(logd)
    n, p = carrier_np(Tvals, d, Eg)
    return logA + m * np.log(Tvals) - np.log(n + p)


def logR1_model_unequal(params, Tvals=T):
    logA, logd, Eg, m, logeta = params
    d = np.exp(logd)
    eta = np.exp(logeta)
    n, p = carrier_np(Tvals, d, Eg)
    return logA + m * np.log(Tvals) - np.log(n + eta * p)


def fit_r1_equal(y, p0=None):
    if p0 is None:
        p0 = np.array([np.log(4.46e-10), np.log(5.01e-9), 0.723, 1.66])

    lower = np.array([np.log(1e-20), np.log(1e-13), 0.2, -5.0])
    upper = np.array([np.log(1e10), np.log(1e-4), 1.5, 8.0])

    result = least_squares(
        lambda p: y - logR1_model_equal(p),
        p0,
        bounds=(lower, upper),
        max_nfev=50000,
        xtol=1e-11,
        ftol=1e-11,
        gtol=1e-11,
    )

    p = result.x
    yhat = logR1_model_equal(p)
    res = y - yhat
    rss, std, aic, bic, acf = metrics(res, 4)

    return {
        "params": p,
        "logA": p[0],
        "d": np.exp(p[1]),
        "Eg": p[2],
        "m": p[3],
        "eta": 1.0,
        "res": res,
        "std": std,
        "bic": bic,
        "acf1": acf,
        "yhat": yhat,
        "success": result.success,
    }


def fit_r1_unequal(y, p0=None):
    if p0 is None:
        p0 = np.array([np.log(4.46e-10), np.log(4.46e-9), 0.766, 1.65, np.log(0.43)])

    lower = np.array([np.log(1e-20), np.log(1e-13), 0.2, -5.0, np.log(0.02)])
    upper = np.array([np.log(1e10), np.log(1e-4), 1.5, 8.0, np.log(20.0)])

    result = least_squares(
        lambda p: y - logR1_model_unequal(p),
        p0,
        bounds=(lower, upper),
        max_nfev=50000,
        xtol=1e-11,
        ftol=1e-11,
        gtol=1e-11,
    )

    p = result.x
    yhat = logR1_model_unequal(p)
    res = y - yhat
    rss, std, aic, bic, acf = metrics(res, 5)

    return {
        "params": p,
        "logA": p[0],
        "d": np.exp(p[1]),
        "Eg": p[2],
        "m": p[3],
        "eta": np.exp(p[4]),
        "res": res,
        "std": std,
        "bic": bic,
        "acf1": acf,
        "yhat": yhat,
        "success": result.success,
    }


r1_equal_real = fit_r1_equal(lnR1)
r1_unequal_real = fit_r1_unequal(lnR1)

print("\nR1 real fits")
print("Equal:   Eg =", r1_equal_real["Eg"], "eta =", r1_equal_real["eta"], "std =", r1_equal_real["std"], "acf1 =", r1_equal_real["acf1"])
print("Unequal: Eg =", r1_unequal_real["Eg"], "eta =", r1_unequal_real["eta"], "std =", r1_unequal_real["std"], "acf1 =", r1_unequal_real["acf1"])

r1_truth_y = r1_unequal_real["yhat"]
r1_noise_source = r1_unequal_real["res"]

p0_equal = r1_equal_real["params"]
p0_unequal = r1_unequal_real["params"]

# =========================================
# Simulation loop
# =========================================

r4_rows = []
r1_rows = []

for i in range(N_SIM):
    if (i + 1) % 25 == 0:
        print("simulation", i + 1, "of", N_SIM)

    # R4 synthetic data from true prefactor model.
    y4_sim = r4_truth_y + moving_block_sample(r4_noise_source, BLOCK_LEN, rng)

    fit4_0 = fit_r4_M0(y4_sim)
    fit4_1 = fit_r4_M1(y4_sim)

    r4_rows.append({
        "sim": i,
        "M0_Eg": fit4_0["Eg"],
        "M0_std": fit4_0["std"],
        "M0_bic": fit4_0["bic"],
        "M0_acf1": fit4_0["acf1"],
        "M1_Eg": fit4_1["Eg"],
        "M1_C": fit4_1["C"],
        "M1_std": fit4_1["std"],
        "M1_bic": fit4_1["bic"],
        "M1_acf1": fit4_1["acf1"],
        "selected": "M1" if fit4_1["bic"] < fit4_0["bic"] else "M0",
    })

    # R1 synthetic data from true unequal mobility model.
    y1_sim = r1_truth_y + moving_block_sample(r1_noise_source, BLOCK_LEN, rng)

    fit1_equal = fit_r1_equal(y1_sim, p0=p0_equal)
    fit1_unequal = fit_r1_unequal(y1_sim, p0=p0_unequal)

    r1_rows.append({
        "sim": i,
        "equal_Eg": fit1_equal["Eg"],
        "equal_m": fit1_equal["m"],
        "equal_d": fit1_equal["d"],
        "equal_std": fit1_equal["std"],
        "equal_bic": fit1_equal["bic"],
        "equal_acf1": fit1_equal["acf1"],
        "unequal_Eg": fit1_unequal["Eg"],
        "unequal_m": fit1_unequal["m"],
        "unequal_d": fit1_unequal["d"],
        "unequal_eta": fit1_unequal["eta"],
        "unequal_std": fit1_unequal["std"],
        "unequal_bic": fit1_unequal["bic"],
        "unequal_acf1": fit1_unequal["acf1"],
        "selected": "unequal" if fit1_unequal["bic"] < fit1_equal["bic"] else "equal",
        "success_equal": int(fit1_equal["success"]),
        "success_unequal": int(fit1_unequal["success"]),
    })


r4_sim = pd.DataFrame(r4_rows)
r1_sim = pd.DataFrame(r1_rows)

r4_sim_path = out_dir / "adv_simulation_r4_prefactor_truth.csv"
r1_sim_path = out_dir / "adv_simulation_r1_unequal_mobility_truth.csv"

r4_sim.to_csv(r4_sim_path, index=False)
r1_sim.to_csv(r1_sim_path, index=False)

print("\nSaved simulation samples:")
print(r4_sim_path)
print(r1_sim_path)

# =========================================
# Lag simulation
# =========================================

tau_values = [0, 5, 10, 25, 50, 100, 200]
lag_rows = []

A4 = r4_M1_real["A"]
B4 = r4_M1_real["B"]
C4 = r4_M1_real["C"]

def r4_prefactor_y(Tvals):
    return A4 + B4 / Tvals + C4 * np.log(Tvals)

for tau in tau_values:
    Ts = T - tau * dTdt

    # Keep Ts positive. It will be positive for these tau values.
    y_lag_true = r4_prefactor_y(Ts)

    fit_no_lag = fit_r4_M1(y_lag_true)
    res = fit_no_lag["res"]

    lag_rows.append({
        "tau_true_s": tau,
        "std_if_lag_ignored": fit_no_lag["std"],
        "acf1_if_lag_ignored": fit_no_lag["acf1"],
        "max_abs_residual": np.max(np.abs(res)),
    })

lag_table = pd.DataFrame(lag_rows)
lag_path = out_dir / "adv_simulation_thermal_lag_signature.csv"
lag_table.to_csv(lag_path, index=False)

print("\nThermal lag simulation:")
print(lag_table.to_string(index=False))
print("saved:", lag_path)

# =========================================
# Summary
# =========================================

def ci(vals):
    vals = np.asarray(vals, dtype=float)
    return np.percentile(vals, [2.5, 16, 50, 84, 97.5])

summary_rows = []

summary_rows.append({
    "result": "R4 prefactor truth selected M1 fraction",
    "value": np.mean(r4_sim["selected"] == "M1"),
})

summary_rows.append({
    "result": "R4 M0 apparent Eg median",
    "value": np.median(r4_sim["M0_Eg"]),
})

summary_rows.append({
    "result": "R4 M1 true Eg from B",
    "value": r4_M1_real["Eg"],
})

summary_rows.append({
    "result": "R4 M1 recovered C median",
    "value": np.median(r4_sim["M1_C"]),
})

summary_rows.append({
    "result": "R4 true C",
    "value": r4_M1_real["C"],
})

summary_rows.append({
    "result": "R1 unequal truth selected unequal fraction",
    "value": np.mean(r1_sim["selected"] == "unequal"),
})

summary_rows.append({
    "result": "R1 eta recovered median",
    "value": np.median(r1_sim["unequal_eta"]),
})

summary_rows.append({
    "result": "R1 eta true",
    "value": r1_unequal_real["eta"],
})

summary_rows.append({
    "result": "R1 unequal Eg recovered median",
    "value": np.median(r1_sim["unequal_Eg"]),
})

summary_rows.append({
    "result": "R1 unequal Eg true",
    "value": r1_unequal_real["Eg"],
})

summary = pd.DataFrame(summary_rows)
summary_path = out_dir / "adv_simulation_summary.csv"
summary.to_csv(summary_path, index=False)

print("\nSimulation summary:")
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
print(summary.to_string(index=False))
print("saved:", summary_path)

# =========================================
# Plots
# =========================================

# R4 apparent Eg bias.
fig, ax = plt.subplots(figsize=(8, 5))
ax.hist(r4_sim["M0_Eg"], bins=30, alpha=0.55, label="M0 apparent Eg")
ax.hist(r4_sim["M1_Eg"], bins=30, alpha=0.55, label="M1 Eg from B")
ax.axvline(r4_M0_real["Eg"], linestyle=":", linewidth=1.5, label="real M0 Eg")
ax.axvline(r4_M1_real["Eg"], linestyle="--", linewidth=1.5, label="real M1 Eg")
ax.set_xlabel("Eg estimate (eV)")
ax.set_ylabel("count")
ax.set_title("Simulation: R4 prefactor truth creates apparent Arrhenius Eg bias")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_sim_r4_Eg_bias_histogram.pdf")
plt.close(fig)

# R4 model selection BIC difference.
fig, ax = plt.subplots(figsize=(8, 5))
delta_bic_r4 = r4_sim["M0_bic"] - r4_sim["M1_bic"]
ax.hist(delta_bic_r4, bins=30)
ax.axvline(0, linestyle=":", linewidth=1.5)
ax.set_xlabel("BIC(M0) minus BIC(M1)")
ax.set_ylabel("count")
ax.set_title("Simulation: R4 prefactor model selection")
ax.grid(True, alpha=0.3)
savefig(fig, "adv_sim_r4_bic_difference.pdf")
plt.close(fig)

# R1 eta recovery.
fig, ax = plt.subplots(figsize=(8, 5))
ax.hist(r1_sim["unequal_eta"], bins=30)
ax.axvline(r1_unequal_real["eta"], linestyle=":", linewidth=1.5, label="true eta from real fit")
ax.set_xlabel("recovered eta")
ax.set_ylabel("count")
ax.set_title("Simulation: R1 eta recovery")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_sim_r1_eta_recovery.pdf")
plt.close(fig)

# R1 BIC difference.
fig, ax = plt.subplots(figsize=(8, 5))
delta_bic_r1 = r1_sim["equal_bic"] - r1_sim["unequal_bic"]
ax.hist(delta_bic_r1, bins=30)
ax.axvline(0, linestyle=":", linewidth=1.5)
ax.set_xlabel("BIC(equal mobility) minus BIC(unequal mobility)")
ax.set_ylabel("count")
ax.set_title("Simulation: R1 unequal mobility model selection")
ax.grid(True, alpha=0.3)
savefig(fig, "adv_sim_r1_bic_difference.pdf")
plt.close(fig)

# Lag signature.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(lag_table["tau_true_s"], lag_table["std_if_lag_ignored"], marker="o")
ax.set_xlabel("true thermal lag tau (s)")
ax.set_ylabel("residual std in ln(R4) if lag ignored")
ax.set_title("Simulation: thermal lag signature under R4 prefactor model")
ax.grid(True, alpha=0.3)
savefig(fig, "adv_sim_thermal_lag_residual_scale.pdf")
plt.close(fig)

# Example simulated residuals.
example_r4 = fit_r4_M0(r4_truth_y + moving_block_sample(r4_noise_source, BLOCK_LEN, rng))
example_r1_equal = fit_r1_equal(r1_truth_y + moving_block_sample(r1_noise_source, BLOCK_LEN, rng), p0=p0_equal)
example_r1_unequal = fit_r1_unequal(r1_truth_y + moving_block_sample(r1_noise_source, BLOCK_LEN, rng), p0=p0_unequal)

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, example_r4["res"], marker="o", linestyle="None", markersize=3)
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R4)")
ax.set_title("Example simulation: fitting R4 prefactor truth with M0")
ax.grid(True, alpha=0.3)
savefig(fig, "adv_sim_example_r4_wrong_model_residual.pdf")
plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, example_r1_equal["res"], marker="o", linestyle="None", markersize=3, label="equal mobility fit")
ax.plot(T, example_r1_unequal["res"], marker="o", linestyle="None", markersize=3, label="unequal mobility fit")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R1)")
ax.set_title("Example simulation: R1 unequal mobility truth")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_sim_example_r1_wrong_vs_right_model_residual.pdf")
plt.close(fig)

# =========================================
# Markdown report
# =========================================

md_path = out_dir / "numerical_simulation_output.md"

def to_md(df):
    try:
        return df.to_markdown(index=False)
    except Exception:
        return "```\n" + df.to_string(index=False) + "\n```"

def to_md_series(s):
    try:
        return s.to_markdown()
    except Exception:
        return "```\n" + s.to_string() + "\n```"

with open(md_path, "w", encoding="utf-8") as f:
    f.write("# Numerical Simulation Suite\n\n")
    f.write(f"N_SIM = {N_SIM}\n\n")
    f.write(f"BLOCK_LEN = {BLOCK_LEN}\n\n")
    f.write("## Simulation summary\n\n")
    f.write(to_md(summary))
    f.write("\n\n## R4 selection counts\n\n")
    f.write(to_md_series(r4_sim["selected"].value_counts()))
    f.write("\n\n## R1 selection counts\n\n")
    f.write(to_md_series(r1_sim["selected"].value_counts()))
    f.write("\n\n## Thermal lag signature\n\n")
    f.write(to_md(lag_table))
    f.write("\n")

print("\nSaved markdown:")
print(md_path)

print("\nR4 selection counts:")
print(r4_sim["selected"].value_counts())

print("\nR1 selection counts:")
print(r1_sim["selected"].value_counts())

print("\nDONE. Item 7 simulation suite complete.")
