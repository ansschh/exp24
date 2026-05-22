from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re

# =========================================
# R4 local activation analysis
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
R4 = raw[:, 5]

x = 1.0 / T
y = np.log(R4)

print("rows =", len(raw))
print("T range =", T.min(), T.max())
print("R4 range =", R4.min(), R4.max())

# =========================================
# Global fits
# =========================================

# Baseline, y = A + B/T
X0 = np.column_stack([np.ones_like(T), x])
beta0, *_ = np.linalg.lstsq(X0, y, rcond=None)
A0, B0 = beta0
yhat0 = X0 @ beta0
res0 = y - yhat0
Eg0 = 2 * kB * B0

# Prefactor model, y = A + B/T + C lnT
X1 = np.column_stack([np.ones_like(T), x, np.log(T)])
beta1, *_ = np.linalg.lstsq(X1, y, rcond=None)
A1, B1, C1 = beta1
yhat1 = X1 @ beta1
res1 = y - yhat1
Eg1 = 2 * kB * B1

print("\nGlobal models")
print("M0: A =", A0, "B =", B0, "Eg =", Eg0, "res std =", np.std(res0, ddof=2))
print("M1: A =", A1, "B =", B1, "C =", C1, "Eg =", Eg1, "res std =", np.std(res1, ddof=3))

# =========================================
# Local slope function
# =========================================

def local_slopes(x, y, T, window):
    if window % 2 == 0:
        raise ValueError("window must be odd")

    half = window // 2

    centers_T = []
    centers_x = []
    slopes = []
    intercepts = []
    slope_se = []

    for i in range(half, len(x) - half):
        sl = slice(i - half, i + half + 1)

        xw = x[sl]
        yw = y[sl]

        X = np.column_stack([np.ones_like(xw), xw])
        beta, *_ = np.linalg.lstsq(X, yw, rcond=None)

        yhat = X @ beta
        resid = yw - yhat

        n = len(xw)
        p = 2
        sigma2 = np.sum(resid**2) / (n - p)
        cov = sigma2 * np.linalg.inv(X.T @ X)

        centers_T.append(T[i])
        centers_x.append(x[i])
        intercepts.append(beta[0])
        slopes.append(beta[1])
        slope_se.append(np.sqrt(cov[1, 1]))

    return pd.DataFrame({
        "T_K": centers_T,
        "invT": centers_x,
        "B_app": slopes,
        "B_app_se": slope_se,
        "Eg_app_eV": 2 * kB * np.array(slopes),
        "Eg_app_se_eV": 2 * kB * np.array(slope_se)
    })

windows = [21, 31, 41]

local_results = {}
for w in windows:
    local_results[w] = local_slopes(x, y, T, w)

# Use 31 point result as main analysis.
main_window = 31
local = local_results[main_window]

# =========================================
# Fit B_app versus T
# =========================================

# If prefactor model is good:
# B_app = B minus C*T
# slope of B_app vs T equals minus C

Tloc = local["T_K"].to_numpy()
Bapp = local["B_app"].to_numpy()

XB = np.column_stack([np.ones_like(Tloc), Tloc])
betaB, *_ = np.linalg.lstsq(XB, Bapp, rcond=None)
B_intercept, B_slope_T = betaB

Bapp_fit = XB @ betaB
Bapp_res = Bapp - Bapp_fit

C_from_local = -B_slope_T
Eg_intercept_from_local = 2 * kB * B_intercept

print("\nLocal activation analysis, window =", main_window)
print("B_app range =", Bapp.min(), Bapp.max())
print("Eg_app range =", (2*kB*Bapp).min(), (2*kB*Bapp).max())
print("B_app approx =", B_intercept, "+", B_slope_T, "* T")
print("C inferred from local slope =", C_from_local)
print("Eg from intercept =", Eg_intercept_from_local, "eV")
print("local B_app residual std =", np.std(Bapp_res, ddof=2))

# =========================================
# Plots
# =========================================

def savefig(fig, filename):
    path = out_dir / filename
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)

# Plot local apparent Eg.
fig, ax = plt.subplots(figsize=(8, 5))

for w in windows:
    df = local_results[w]
    ax.plot(
        df["T_K"],
        df["Eg_app_eV"],
        marker="o",
        linestyle="-",
        markersize=3,
        label=f"window {w}"
    )

ax.axhline(Eg0, linestyle=":", linewidth=1.5, label=f"M0 global Eg = {Eg0:.3f} eV")
ax.axhline(Eg1, linestyle="--", linewidth=1.5, label=f"M1 global B Eg = {Eg1:.3f} eV")

ax.set_xlabel("Temperature (K)")
ax.set_ylabel("local apparent Eg (eV)")
ax.set_title("R4 local apparent activation energy")
ax.grid(True, alpha=0.3)
ax.legend()

savefig(fig, "adv_r4_local_apparent_Eg_vs_T.pdf")
plt.close(fig)

# Plot B_app and prefactor prediction.
fig, ax = plt.subplots(figsize=(8, 5))

ax.errorbar(
    local["T_K"],
    local["B_app"],
    yerr=local["B_app_se"],
    fmt="o",
    markersize=3,
    capsize=2,
    label="local slope"
)

Tline = np.linspace(local["T_K"].min(), local["T_K"].max(), 400)
ax.plot(Tline, B_intercept + B_slope_T*Tline, label="linear fit to local slope")
ax.plot(Tline, B1 - C1*Tline, label="global prefactor prediction")

ax.set_xlabel("Temperature (K)")
ax.set_ylabel("B_app = d ln(R4) / d(1/T)")
ax.set_title("R4 local activation slope")
ax.grid(True, alpha=0.3)
ax.legend()

savefig(fig, "adv_r4_local_Bapp_vs_T.pdf")
plt.close(fig)

# Compare residuals M0 and M1.
fig, ax = plt.subplots(figsize=(8, 5))

ax.plot(T, res0, marker="o", linestyle="None", markersize=3, label="M0 baseline")
ax.plot(T, res1, marker="o", linestyle="None", markersize=3, label="M1 prefactor")
ax.axhline(0, linestyle=":", linewidth=1)

ax.set_xlabel("Temperature (K)")
ax.set_ylabel("residual in ln(R4)")
ax.set_title("R4 residuals after prefactor correction")
ax.grid(True, alpha=0.3)
ax.legend()

savefig(fig, "adv_r4_prefactor_residual_comparison.pdf")
plt.close(fig)

# Local slope linearity residual.
fig, ax = plt.subplots(figsize=(8, 5))

ax.plot(Tloc, Bapp_res, marker="o", linestyle="None", markersize=3)
ax.axhline(0, linestyle=":", linewidth=1)

ax.set_xlabel("Temperature (K)")
ax.set_ylabel("B_app residual")
ax.set_title("Residuals of linear B_app(T) relation")
ax.grid(True, alpha=0.3)

savefig(fig, "adv_r4_local_Bapp_linearity_residuals.pdf")
plt.close(fig)

# =========================================
# Exports
# =========================================

local_path = out_dir / "adv_r4_local_activation_window31.csv"
local.to_csv(local_path, index=False)

summary = pd.DataFrame({
    "quantity": [
        "M0_A",
        "M0_B",
        "M0_Eg_eV",
        "M0_resid_std",
        "M1_A",
        "M1_B",
        "M1_C",
        "M1_Eg_from_B_eV",
        "M1_resid_std",
        "local_window",
        "local_Bapp_min",
        "local_Bapp_max",
        "local_Egapp_min_eV",
        "local_Egapp_max_eV",
        "local_B_intercept",
        "local_B_slope_vs_T",
        "local_C_inferred",
        "local_Eg_intercept_eV",
        "local_Bapp_line_resid_std"
    ],
    "value": [
        A0,
        B0,
        Eg0,
        np.std(res0, ddof=2),
        A1,
        B1,
        C1,
        Eg1,
        np.std(res1, ddof=3),
        main_window,
        Bapp.min(),
        Bapp.max(),
        (2*kB*Bapp).min(),
        (2*kB*Bapp).max(),
        B_intercept,
        B_slope_T,
        C_from_local,
        Eg_intercept_from_local,
        np.std(Bapp_res, ddof=2)
    ]
})

summary_path = out_dir / "adv_r4_local_activation_summary.csv"
summary.to_csv(summary_path, index=False)

print("\nSaved local activation data:")
print(local_path)
print("\nSaved summary:")
print(summary_path)

print("\nSummary")
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
print(summary.to_string(index=False))
