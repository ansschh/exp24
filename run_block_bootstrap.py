from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re
from scipy.optimize import least_squares

# =========================================
# Final uncertainty model
# block bootstrap for headline parameters
# =========================================

search_roots = [
    Path(r"C:\Users\ansht\Downloads\exp24"),
    Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\exp24"),
]

out_dir = Path(r"C:\Users\ansht\Downloads\exp24\curvefit_saved_pdfs\advanced_analysis_python")
out_dir.mkdir(parents=True, exist_ok=True)

N_BOOT = 400
BLOCK_FULL = 15
BLOCK_TAIL = 7
SEED = 2405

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
R3 = raw[:, 4]
R4 = raw[:, 5]

print("Rows =", len(raw))
print("T range =", T.min(), T.max())

# =========================================
# Bootstrap index tools
# =========================================

def moving_block_indices(n, block_len, rng):
    starts = rng.integers(0, n - block_len + 1, size=int(np.ceil(n / block_len)))
    idx = np.concatenate([np.arange(s, s + block_len) for s in starts])
    return idx[:n]


def sort_by_temperature(Tb, *arrays):
    order = np.argsort(Tb)
    return (Tb[order],) + tuple(a[order] for a in arrays)


# =========================================
# Fit functions
# =========================================

def fit_copper(T, R3):
    Tc = T - 273.15
    X = np.column_stack([np.ones_like(Tc), Tc])
    beta, *_ = np.linalg.lstsq(X, R3, rcond=None)
    a, b = beta

    alpha0 = b / a
    alpha20 = b / (a + 20 * b)

    return {
        "R3_a": a,
        "R3_b": b,
        "R3_alpha0": alpha0,
        "R3_alpha20": alpha20,
    }


def fit_r4_arrhenius(T, R4):
    x = 1 / T
    y = np.log(R4)
    X = np.column_stack([np.ones_like(T), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    A, B = beta
    res = y - X @ beta

    return {
        "R4_M0_A": A,
        "R4_M0_B": B,
        "R4_M0_Eg_eV": 2 * kB * B,
        "R4_M0_resid_std": np.std(res, ddof=2),
    }


def fit_r4_prefactor(T, R4):
    y = np.log(R4)
    X = np.column_stack([np.ones_like(T), 1/T, np.log(T)])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    A, B, C = beta
    res = y - X @ beta

    return {
        "R4_M1_A": A,
        "R4_M1_B": B,
        "R4_M1_C": C,
        "R4_M1_Eg_from_B_eV": 2 * kB * B,
        "R4_M1_resid_std": np.std(res, ddof=3),
    }


def fit_r1_tail(T, R1, tail_min=360.6):
    mask = T >= tail_min
    Tt = T[mask]
    R1t = R1[mask]

    if len(Tt) < 8:
        return {
            "R1_tail_Eg_eV": np.nan,
            "R1_tail_B": np.nan,
            "R1_tail_n": len(Tt),
            "R1_tail_resid_std": np.nan,
        }

    x = 1 / Tt
    y = np.log(R1t)

    X = np.column_stack([np.ones_like(x), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    A, B = beta
    res = y - X @ beta

    return {
        "R1_tail_A": A,
        "R1_tail_B": B,
        "R1_tail_Eg_eV": 2 * kB * B,
        "R1_tail_n": len(Tt),
        "R1_tail_resid_std": np.std(res, ddof=2),
    }


def fi_fraction(T, Eg, f300=f300_Ge):
    return f300 * (T / 300.0)**1.5 * np.exp(
        -Eg / (2 * kB) * (1 / T - 1 / 300.0)
    )


def carrier_np(T, d, Eg):
    fi = fi_fraction(T, Eg)
    s = np.sqrt(d**2 + 4 * fi**2)
    n = (d + s) / 2
    p = (-d + s) / 2
    return n, p


def logR1_mobility_model(params, T):
    logA, logd, Eg, m, logeta = params

    d = np.exp(logd)
    eta = np.exp(logeta)

    n, p = carrier_np(T, d, Eg)

    return logA + m * np.log(T) - np.log(n + eta * p)


def fit_r1_mobility(T, R1, p0=None):
    y = np.log(R1)

    if p0 is None:
        p0 = np.array([
            np.log(4.46e-10),
            np.log(4.46e-9),
            0.766,
            1.65,
            np.log(0.43),
        ])

    lower = np.array([
        np.log(1e-20),
        np.log(1e-13),
        0.2,
        -5.0,
        np.log(0.02),
    ])

    upper = np.array([
        np.log(1e10),
        np.log(1e-4),
        1.5,
        8.0,
        np.log(20.0),
    ])

    result = least_squares(
        lambda p: y - logR1_mobility_model(p, T),
        x0=np.array(p0, dtype=float),
        bounds=(lower, upper),
        max_nfev=50000,
        xtol=1e-11,
        ftol=1e-11,
        gtol=1e-11,
    )

    p = result.x
    yhat = logR1_mobility_model(p, T)
    res = y - yhat

    logA, logd, Eg, m, logeta = p

    d = np.exp(logd)
    eta = np.exp(logeta)

    # Crossover where 2 fi = d.
    Tline = np.linspace(np.min(T), np.max(T), 600)
    fi_line = fi_fraction(Tline, Eg)
    Tcross = Tline[np.argmin(np.abs(2 * fi_line - d))]

    return {
        "R1_mob_logA": logA,
        "R1_mob_A": np.exp(logA),
        "R1_mob_logd": logd,
        "R1_mob_d": d,
        "R1_mob_Eg_eV": Eg,
        "R1_mob_m": m,
        "R1_mob_logeta": logeta,
        "R1_mob_eta": eta,
        "R1_mob_resid_std": np.std(res, ddof=5),
        "R1_mob_Tcross_K": Tcross,
        "R1_mob_success": int(result.success),
    }


# =========================================
# Original fits
# =========================================

original = {}
original.update(fit_copper(T, R3))
original.update(fit_r4_arrhenius(T, R4))
original.update(fit_r4_prefactor(T, R4))
original.update(fit_r1_tail(T, R1))

r1_original = fit_r1_mobility(T, R1)
original.update(r1_original)

p0_r1 = np.array([
    r1_original["R1_mob_logA"],
    r1_original["R1_mob_logd"],
    r1_original["R1_mob_Eg_eV"],
    r1_original["R1_mob_m"],
    r1_original["R1_mob_logeta"],
])

print("\nOriginal headline parameters")
for key in [
    "R3_alpha20",
    "R4_M0_Eg_eV",
    "R4_M1_C",
    "R4_M1_Eg_from_B_eV",
    "R1_tail_Eg_eV",
    "R1_mob_Eg_eV",
    "R1_mob_d",
    "R1_mob_m",
    "R1_mob_eta",
    "R1_mob_Tcross_K",
]:
    print(key, "=", original[key])

# =========================================
# Bootstrap loop
# =========================================

rows = []

for b in range(N_BOOT):
    if (b + 1) % 25 == 0:
        print("bootstrap", b + 1, "of", N_BOOT)

    idx = moving_block_indices(len(T), BLOCK_FULL, rng)

    Tb, R1b, R3b, R4b = sort_by_temperature(
        T[idx],
        R1[idx],
        R3[idx],
        R4[idx],
    )

    row = {"bootstrap_id": b}

    try:
        row.update(fit_copper(Tb, R3b))
    except Exception:
        pass

    try:
        row.update(fit_r4_arrhenius(Tb, R4b))
    except Exception:
        pass

    try:
        row.update(fit_r4_prefactor(Tb, R4b))
    except Exception:
        pass

    try:
        row.update(fit_r1_tail(Tb, R1b))
    except Exception:
        pass

    try:
        row.update(fit_r1_mobility(Tb, R1b, p0=p0_r1))
    except Exception as e:
        row["R1_mob_success"] = 0
        row["R1_mob_error"] = str(e)

    rows.append(row)

boot = pd.DataFrame(rows)

boot_path = out_dir / "adv_block_bootstrap_samples.csv"
boot.to_csv(boot_path, index=False)

print("\nSaved bootstrap samples:")
print(boot_path)

# =========================================
# Summary table
# =========================================

parameters = [
    "R3_alpha0",
    "R3_alpha20",
    "R4_M0_Eg_eV",
    "R4_M1_C",
    "R4_M1_Eg_from_B_eV",
    "R1_tail_Eg_eV",
    "R1_mob_Eg_eV",
    "R1_mob_d",
    "R1_mob_m",
    "R1_mob_eta",
    "R1_mob_Tcross_K",
]

summary_rows = []

for p in parameters:
    vals = pd.to_numeric(boot.get(p, pd.Series(dtype=float)), errors="coerce").dropna().to_numpy()

    if len(vals) == 0:
        continue

    summary_rows.append({
        "parameter": p,
        "original_value": original.get(p, np.nan),
        "bootstrap_n": len(vals),
        "bootstrap_mean": np.mean(vals),
        "bootstrap_std": np.std(vals, ddof=1),
        "ci16": np.percentile(vals, 16),
        "ci50": np.percentile(vals, 50),
        "ci84": np.percentile(vals, 84),
        "ci2p5": np.percentile(vals, 2.5),
        "ci97p5": np.percentile(vals, 97.5),
    })

summary = pd.DataFrame(summary_rows)

summary_path = out_dir / "adv_block_bootstrap_summary.csv"
summary.to_csv(summary_path, index=False)

print("\nBootstrap summary")
pd.set_option("display.width", 260)
pd.set_option("display.max_columns", 20)
print(summary.to_string(index=False))
print("\nSaved summary:")
print(summary_path)

# =========================================
# Histograms
# =========================================

hist_params = [
    ("R3_alpha20", "Copper alpha20"),
    ("R4_M0_Eg_eV", "R4 Arrhenius Eg"),
    ("R4_M1_C", "R4 prefactor C"),
    ("R1_tail_Eg_eV", "R1 tail Eg"),
    ("R1_mob_Eg_eV", "R1 mobility model Eg"),
    ("R1_mob_eta", "R1 eta"),
    ("R1_mob_d", "R1 dopant fraction"),
    ("R1_mob_m", "R1 mobility exponent"),
    ("R1_mob_Tcross_K", "R1 crossover temperature"),
]

for p, title in hist_params:
    if p not in boot.columns:
        continue

    vals = pd.to_numeric(boot[p], errors="coerce").dropna().to_numpy()

    if len(vals) < 10:
        continue

    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    ax.hist(vals, bins=30)
    ax.axvline(original.get(p, np.nan), linestyle=":", linewidth=1.5)
    ax.set_xlabel(p)
    ax.set_ylabel("count")
    ax.set_title(title + " block bootstrap distribution")
    ax.grid(True, alpha=0.3)

    path = out_dir / f"adv_bootstrap_hist_{p}.pdf"
    fig.savefig(path, bbox_inches="tight")
    print("saved:", path)
    plt.close(fig)

# =========================================
# Markdown report
# =========================================

md_path = out_dir / "block_bootstrap_uncertainty_output.md"

with open(md_path, "w", encoding="utf-8") as f:
    f.write("# Block Bootstrap Uncertainty Model\n\n")
    f.write(f"N_BOOT = {N_BOOT}\n\n")
    f.write(f"BLOCK_FULL = {BLOCK_FULL}\n\n")
    f.write("## Original headline parameters\n\n")
    f.write(pd.DataFrame(
        {"parameter": list(original.keys()), "value": list(original.values())}
    ).to_string(index=False))
    f.write("\n\n## Bootstrap summary\n\n")
    f.write(summary.to_string(index=False))
    f.write("\n")

print("\nSaved markdown:")
print(md_path)
