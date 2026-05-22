from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re

# =========================================
# R4 Steinhart Hart benchmark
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
R4 = raw[:, 5]

L = np.log(R4)
invT = 1 / T

print("rows =", len(T))
print("T range =", T.min(), T.max())
print("R4 range =", R4.min(), R4.max())

# =========================================
# Helper functions
# =========================================

def acf1(res):
    r = np.asarray(res, dtype=float)
    r = r - np.mean(r)
    return np.corrcoef(r[:-1], r[1:])[0, 1]


def metrics(res, n_params):
    n = len(res)
    rss = float(np.sum(res**2))
    std = np.std(res, ddof=n_params)
    aic = n * np.log(rss / n) + 2 * n_params
    bic = n * np.log(rss / n) + n_params * np.log(n)
    return rss, std, aic, bic, acf1(res)


def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)


# =========================================
# Model M0: Arrhenius
# ln R = A + B/T
# =========================================

X0 = np.column_stack([np.ones_like(T), invT])
beta0, *_ = np.linalg.lstsq(X0, L, rcond=None)

A0, B0 = beta0
Lhat0 = X0 @ beta0
resL0 = L - Lhat0
Eg0 = 2 * kB * B0

# =========================================
# Model M1: physical prefactor
# ln R = A + B/T + C ln T
# =========================================

X1 = np.column_stack([np.ones_like(T), invT, np.log(T)])
beta1, *_ = np.linalg.lstsq(X1, L, rcond=None)

A1, B1, C1 = beta1
Lhat1 = X1 @ beta1
resL1 = L - Lhat1
Eg1 = 2 * kB * B1

# =========================================
# Model SH: Steinhart Hart
# 1/T = A + B ln R + C (ln R)^3
# =========================================

Xsh = np.column_stack([np.ones_like(L), L, L**3])
beta_sh, *_ = np.linalg.lstsq(Xsh, invT, rcond=None)

Ash, Bsh, Csh = beta_sh
invT_hat_sh = Xsh @ beta_sh
T_hat_sh = 1 / invT_hat_sh
resT_sh = T - T_hat_sh

# Invert SH to compare residuals in ln R at the same measured T.
# Solve C L^3 + B L + A minus 1/T = 0.
def invert_sh_for_L(invT_value, L_observed):
    if abs(Csh) < 1e-30:
        return (invT_value - Ash) / Bsh

    coeffs = [Csh, 0.0, Bsh, Ash - invT_value]
    roots = np.roots(coeffs)

    real_roots = np.real(roots[np.abs(np.imag(roots)) < 1e-7])

    if len(real_roots) == 0:
        return np.nan

    return real_roots[np.argmin(np.abs(real_roots - L_observed))]


Lhat_sh = np.array([
    invert_sh_for_L(z, lobs)
    for z, lobs in zip(invT, L)
])

resL_sh = L - Lhat_sh

# =========================================
# Model comparison using ln R residuals
# =========================================

models = [
    {
        "model": "M0 Arrhenius",
        "n_params": 2,
        "resL": resL0,
        "Eg_eV": Eg0,
    },
    {
        "model": "M1 prefactor",
        "n_params": 3,
        "resL": resL1,
        "Eg_eV": Eg1,
    },
    {
        "model": "SH inverted benchmark",
        "n_params": 3,
        "resL": resL_sh,
        "Eg_eV": np.nan,
    },
]

rows = []

for m in models:
    rss, std, aic, bic, acf = metrics(m["resL"], m["n_params"])

    rows.append({
        "model": m["model"],
        "n_params": m["n_params"],
        "resid_std_lnR": std,
        "rss_lnR": rss,
        "aic_lnR": aic,
        "bic_lnR": bic,
        "acf1_lnR": acf,
        "Eg_eV": m["Eg_eV"],
    })

comparison = pd.DataFrame(rows).sort_values("bic_lnR")

print("\nModel comparison in ln R residual space:")
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
print(comparison.to_string(index=False))

# SH temperature residual metrics.
rssT, stdT, aicT, bicT, acfT = metrics(resT_sh, 3)

print("\nSteinhart Hart coefficients:")
print("A =", Ash)
print("B =", Bsh)
print("C =", Csh)

print("\nSteinhart Hart temperature residuals:")
print("std_T =", stdT, "K")
print("max_abs_T =", np.max(np.abs(resT_sh)), "K")
print("acf1_T =", acfT)

# =========================================
# Plots
# =========================================

# SH calibration plot.
fig, (ax1, ax2) = plt.subplots(
    2, 1,
    figsize=(8, 7),
    sharex=True,
    gridspec_kw={"height_ratios": [3, 1]}
)

ax1.plot(L, invT, marker="o", linestyle="None", markersize=3, label="data")
Lline = np.linspace(L.min(), L.max(), 500)
ax1.plot(
    Lline,
    Ash + Bsh * Lline + Csh * Lline**3,
    linewidth=2,
    label="Steinhart Hart fit"
)
ax1.set_ylabel("1/T (1/K)")
ax1.set_title("R4 Steinhart Hart benchmark")
ax1.grid(True, alpha=0.3)
ax1.legend()

ax2.plot(L, invT - invT_hat_sh, marker="o", linestyle="None", markersize=3)
ax2.axhline(0, linestyle=":", linewidth=1)
ax2.set_xlabel("ln(R4)")
ax2.set_ylabel("residual in 1/T")
ax2.grid(True, alpha=0.3)

savefig(fig, "adv_r4_steinhart_hart_fit.pdf")
plt.close(fig)

# Temperature residual.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, resT_sh, marker="o", linestyle="None", markersize=3)
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("T measured minus T SH predicted (K)")
ax.set_title("R4 Steinhart Hart temperature residual")
ax.grid(True, alpha=0.3)

savefig(fig, "adv_r4_steinhart_hart_temperature_residual.pdf")
plt.close(fig)

# ln R residual comparison.
fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(T, resL0, marker="o", linestyle="None", markersize=3, label="M0 Arrhenius")
ax.plot(T, resL1, marker="o", linestyle="None", markersize=3, label="M1 prefactor")
ax.plot(T, resL_sh, marker="o", linestyle="None", markersize=3, label="SH inverted")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R4)")
ax.set_title("R4 residual comparison with Steinhart Hart")
ax.grid(True, alpha=0.3)
ax.legend()

savefig(fig, "adv_r4_steinhart_hart_lnR_residual_comparison.pdf")
plt.close(fig)

# ACF comparison.
def autocorr(series, max_lag):
    r = np.asarray(series, dtype=float)
    r = r - np.mean(r)
    denom = np.dot(r, r)
    return np.array([np.dot(r[:-lag], r[lag:]) / denom for lag in range(1, max_lag + 1)])

max_lag = min(80, len(T) // 2)

acf0 = autocorr(resL0, max_lag)
acf1_vals = autocorr(resL1, max_lag)
acfsh = autocorr(resL_sh, max_lag)

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(np.arange(1, max_lag + 1), acf0, marker="o", markersize=3, label="M0 Arrhenius")
ax.plot(np.arange(1, max_lag + 1), acf1_vals, marker="o", markersize=3, label="M1 prefactor")
ax.plot(np.arange(1, max_lag + 1), acfsh, marker="o", markersize=3, label="SH inverted")
ax.axhline(0, linestyle=":", linewidth=1)
ax.set_xlabel("lag")
ax.set_ylabel("autocorrelation")
ax.set_title("R4 autocorrelation comparison with Steinhart Hart")
ax.grid(True, alpha=0.3)
ax.legend()

savefig(fig, "adv_r4_steinhart_hart_acf_comparison.pdf")
plt.close(fig)

# Histogram comparison.
fig, ax = plt.subplots(figsize=(8, 5))
ax.hist(resL0, bins=25, alpha=0.4, label="M0 Arrhenius")
ax.hist(resL1, bins=25, alpha=0.4, label="M1 prefactor")
ax.hist(resL_sh, bins=25, alpha=0.4, label="SH inverted")
ax.set_xlabel("residual in ln(R4)")
ax.set_ylabel("count")
ax.set_title("R4 residual histogram comparison")
ax.grid(True, alpha=0.3)
ax.legend()

savefig(fig, "adv_r4_steinhart_hart_histogram_comparison.pdf")
plt.close(fig)

# =========================================
# Export summary
# =========================================

comparison_path = out_dir / "adv_r4_steinhart_hart_model_comparison.csv"
comparison.to_csv(comparison_path, index=False)

coeffs = pd.DataFrame({
    "coefficient": ["A", "B", "C"],
    "value": [Ash, Bsh, Csh],
})

coeffs_path = out_dir / "adv_r4_steinhart_hart_coefficients.csv"
coeffs.to_csv(coeffs_path, index=False)

summary = pd.DataFrame({
    "quantity": [
        "SH_A",
        "SH_B",
        "SH_C",
        "SH_T_resid_std_K",
        "SH_T_resid_max_abs_K",
        "SH_T_resid_acf1",
        "M0_Eg_eV",
        "M1_Eg_from_B_eV",
        "M0_resid_std_lnR",
        "M1_resid_std_lnR",
        "SH_resid_std_lnR",
        "M0_acf1_lnR",
        "M1_acf1_lnR",
        "SH_acf1_lnR",
    ],
    "value": [
        Ash,
        Bsh,
        Csh,
        stdT,
        np.max(np.abs(resT_sh)),
        acfT,
        Eg0,
        Eg1,
        np.std(resL0, ddof=2),
        np.std(resL1, ddof=3),
        np.std(resL_sh, ddof=3),
        acf1(resL0),
        acf1(resL1),
        acf1(resL_sh),
    ],
})

summary_path = out_dir / "adv_r4_steinhart_hart_summary.csv"
summary.to_csv(summary_path, index=False)

md_path = out_dir / "r4_steinhart_hart_output.md"

def to_md(df):
    try:
        return df.to_markdown(index=False)
    except Exception:
        return "```\n" + df.to_string(index=False) + "\n```"

with open(md_path, "w", encoding="utf-8") as f:
    f.write("# R4 Steinhart Hart Benchmark\n\n")
    f.write("## Model comparison in ln R residual space\n\n")
    f.write(to_md(comparison))
    f.write("\n\n## Steinhart Hart coefficients\n\n")
    f.write(to_md(coeffs))
    f.write("\n\n## Summary\n\n")
    f.write(to_md(summary))
    f.write("\n")

print("\nSaved:")
print(comparison_path)
print(coeffs_path)
print(summary_path)
print(md_path)

print("\nInterpretation guide:")
print("If SH has much smaller residuals than M1, it is a strong empirical benchmark.")
print("If SH and M1 are similar, the physical prefactor model already captures most of the useful structure.")
print("If SH removes ACF but M1 does not, then SH is absorbing higher order curvature not captured by C ln T.")
