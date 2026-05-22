from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re
from scipy.optimize import least_squares

# =========================================
# R1 doped semiconductor model analysis
# =========================================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

kB = 8.617333262e-5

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
        raise FileNotFoundError("No valid warm up data file found.")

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

logR1 = np.log(R1)

print("rows =", len(raw))
print("T range =", T.min(), T.max())
print("R1 range =", R1.min(), R1.max())

# =========================================
# Helpers
# =========================================

def metrics(res, n_params):
    n = len(res)
    rss = float(np.sum(res**2))
    aic = n * np.log(rss / n) + 2 * n_params
    bic = n * np.log(rss / n) + n_params * np.log(n)
    acf1 = np.corrcoef(res[:-1], res[1:])[0, 1]
    return rss, np.std(res, ddof=n_params), aic, bic, acf1

def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)

# =========================================
# Tail Arrhenius fit
# =========================================

tail_min_T = 360.6
tail_mask = T >= tail_min_T

T_tail = T[tail_mask]
R1_tail = R1[tail_mask]
x_tail = 1 / T_tail
y_tail = np.log(R1_tail)

Xtail = np.column_stack([np.ones_like(x_tail), x_tail])
beta_tail, *_ = np.linalg.lstsq(Xtail, y_tail, rcond=None)
a_tail, b_tail = beta_tail
res_tail = y_tail - Xtail @ beta_tail
Eg_tail = 2 * kB * b_tail

print("\nHigh temperature tail fit")
print("tail_min_T =", tail_min_T)
print("n_tail =", len(T_tail))
print("a =", a_tail)
print("b =", b_tail)
print("Eg_tail =", Eg_tail)
print("tail residual std =", np.std(res_tail, ddof=2))

# =========================================
# Doped semiconductor model
# =========================================

# Intrinsic ionization fraction at 300 K from lab notes.
f300_Ge = 5.4e-10
f300_Si = 3.0e-13

def fi_fraction(T, Eg, f300):
    return f300 * (T / 300.0)**1.5 * np.exp(
        -Eg / (2 * kB) * (1 / T - 1 / 300.0)
    )

def logR_doped_model(params, T, f300, free_m):
    if free_m:
        logA, logd, Eg, m = params
    else:
        logA, logd, Eg = params
        m = 1.5

    d = np.exp(logd)
    fi = fi_fraction(T, Eg, f300)
    carrier = np.sqrt(d**2 + 4 * fi**2)

    return logA + m * np.log(T) - np.log(carrier)

def fit_doped(name, f300, Eg0, free_m):
    if free_m:
        p0 = np.array([np.log(1e-6), np.log(1e-9), Eg0, 1.5])
        lower = np.array([np.log(1e-20), np.log(1e-13), 0.2, -5.0])
        upper = np.array([np.log(1e10), np.log(1e-4), 1.5, 8.0])
    else:
        p0 = np.array([np.log(1e-6), np.log(1e-9), Eg0])
        lower = np.array([np.log(1e-20), np.log(1e-13), 0.2])
        upper = np.array([np.log(1e10), np.log(1e-4), 1.5])

    def residuals(params):
        return logR1 - logR_doped_model(params, T, f300, free_m)

    result = least_squares(
        residuals,
        p0,
        bounds=(lower, upper),
        max_nfev=50000,
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12
    )

    params = result.x
    yhat = logR_doped_model(params, T, f300, free_m)
    res = logR1 - yhat
    rss, std, aic, bic, acf1 = metrics(res, len(params))

    if free_m:
        logA, logd, Eg, m = params
    else:
        logA, logd, Eg = params
        m = 1.5

    return {
        "name": name,
        "f300": f300,
        "free_m": free_m,
        "params": params,
        "logA": logA,
        "A": np.exp(logA),
        "logd": logd,
        "d": np.exp(logd),
        "Eg": Eg,
        "m": m,
        "yhat": yhat,
        "res": res,
        "rss": rss,
        "std": std,
        "aic": aic,
        "bic": bic,
        "acf1": acf1,
        "hit_lower": np.isclose(params, lower, rtol=0, atol=1e-8),
        "hit_upper": np.isclose(params, upper, rtol=0, atol=1e-8),
    }

fits = [
    fit_doped("Ge fixed m=1.5", f300_Ge, 0.67, free_m=False),
    fit_doped("Ge free m", f300_Ge, 0.67, free_m=True),
    fit_doped("Si fixed m=1.5", f300_Si, 1.12, free_m=False),
    fit_doped("Si free m", f300_Si, 1.12, free_m=True),
]

rows = []
for f in fits:
    rows.append({
        "model": f["name"],
        "f300": f["f300"],
        "free_m": f["free_m"],
        "resid_std": f["std"],
        "rss": f["rss"],
        "aic": f["aic"],
        "bic": f["bic"],
        "acf1": f["acf1"],
        "Eg_eV": f["Eg"],
        "dopant_fraction_d": f["d"],
        "m": f["m"],
        "A": f["A"],
        "hit_lower": ",".join(
            [str(i) for i, hit in enumerate(f["hit_lower"]) if hit]
        ),
        "hit_upper": ",".join(
            [str(i) for i, hit in enumerate(f["hit_upper"]) if hit]
        ),
    })

table = pd.DataFrame(rows).sort_values("bic")
table_path = out_dir / "adv_r1_doped_model_comparison.csv"
table.to_csv(table_path, index=False)

print("\nR1 doped model comparison sorted by BIC")
pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 20)
print(table.to_string(index=False))
print("saved:", table_path)

best_name = table.iloc[0]["model"]
best = next(f for f in fits if f["name"] == best_name)

print("\nBest R1 model:")
print(best["name"])
print("Eg =", best["Eg"])
print("d =", best["d"])
print("m =", best["m"])
print("resid std =", best["std"])
print("acf1 =", best["acf1"])

# =========================================
# Plots
# =========================================

# Raw full curve and best model.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, R1, marker="o", linestyle="None", markersize=3, label="data")
ax.plot(T, np.exp(best["yhat"]), linewidth=2, label=f"best model: {best['name']}")
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("R1 resistance (ohm)")
ax.set_title("R1 doped semiconductor model")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_best_model_R_vs_T.pdf")
plt.close(fig)

# Log residuals for all models.
fig, ax = plt.subplots(figsize=(8, 5))
for f in fits:
    ax.plot(T, f["res"], marker="o", linestyle="None", markersize=2.5, label=f["name"])
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R1)")
ax.set_title("R1 doped model residuals")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_doped_model_residuals.pdf")
plt.close(fig)

# Best model residual.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, best["res"], marker="o", linestyle="None", markersize=3)
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R1)")
ax.set_title(f"R1 best model residuals: {best['name']}")
ax.grid(True, alpha=0.3)
savefig(fig, "adv_r1_best_model_residuals.pdf")
plt.close(fig)

# High temperature tail.
fig, (ax1, ax2) = plt.subplots(
    2, 1, figsize=(8, 7), sharex=True,
    gridspec_kw={"height_ratios": [3, 1]}
)

ax1.plot(x_tail, y_tail, marker="o", linestyle="None", markersize=3, label="tail data")
xline = np.linspace(x_tail.min(), x_tail.max(), 300)
ax1.plot(xline, a_tail + b_tail * xline, label="tail fit")
ax1.set_ylabel("ln(R1)")
ax1.set_title("R1 high temperature tail fit")
ax1.grid(True, alpha=0.3)
ax1.legend()

ax2.plot(x_tail, res_tail, marker="o", linestyle="None", markersize=3)
ax2.axhline(0, linestyle=":", linewidth=1)
ax2.set_xlabel("1/T (1/K)")
ax2.set_ylabel("residual")
ax2.grid(True, alpha=0.3)

savefig(fig, "adv_r1_tail_fit_residuals.pdf")
plt.close(fig)

# Carrier fractions for best model.
Tline = np.linspace(T.min(), T.max(), 500)
fi_line = fi_fraction(Tline, best["Eg"], best["f300"])
d_line = np.full_like(Tline, best["d"])

fig, ax = plt.subplots(figsize=(8, 5))
ax.semilogy(Tline, d_line, label="dopant fraction d")
ax.semilogy(Tline, 2 * fi_line, label="2 intrinsic fraction")
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("carrier fraction scale")
ax.set_title("R1 extrinsic to intrinsic crossover")
ax.grid(True, alpha=0.3)
ax.legend()
savefig(fig, "adv_r1_carrier_crossover.pdf")
plt.close(fig)

# Approximate crossover temperature where 2fi = d.
idx = np.argmin(np.abs(2 * fi_line - best["d"]))
T_cross = Tline[idx]

print("\nApproximate crossover temperature 2fi=d:")
print("T_cross =", T_cross, "K")

# =========================================
# Export summary
# =========================================

summary = pd.DataFrame({
    "quantity": [
        "tail_min_T",
        "tail_n",
        "tail_b",
        "tail_Eg_eV",
        "tail_resid_std",
        "best_model",
        "best_Eg_eV",
        "best_dopant_fraction",
        "best_m",
        "best_resid_std",
        "best_acf1",
        "best_T_cross_2fi_eq_d_K"
    ],
    "value": [
        tail_min_T,
        len(T_tail),
        b_tail,
        Eg_tail,
        np.std(res_tail, ddof=2),
        best["name"],
        best["Eg"],
        best["d"],
        best["m"],
        best["std"],
        best["acf1"],
        T_cross
    ]
})

summary_path = out_dir / "adv_r1_model_summary.csv"
summary.to_csv(summary_path, index=False)

print("\nSummary")
print(summary.to_string(index=False))
print("saved:", summary_path)
