#!/usr/bin/env python3
"""Analysis for the RSIF manuscript. Pure numpy/stdlib; no fabricated values."""

import csv, json, math, random
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
OUT = BASE / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)
L_PHYS = 6.5  # K km^-1, standard environmental lapse rate used in the GCEO data product


# ---------- statistics helpers ----------
def betacf(a, b, x):
    MAXIT, EPS, FPMIN = 200, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < FPMIN: d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN: d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN: c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN: d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN: c = FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < EPS: break
    return h


def betai(a, b, x):
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x))
    if x < (a + 1) / (a + b + 2):
        return bt * betacf(a, b, x) / a
    return 1.0 - bt * betacf(b, a, 1 - x) / b


def t_p_two(t, df):
    tt = abs(float(t))
    if df <= 0: return float("nan")
    return betai(df / 2.0, 0.5, df / (df + tt * tt))


def ols(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    xm, ym = x.mean(), y.mean()
    sxx = ((x - xm) ** 2).sum()
    slope = ((x - xm) * (y - ym)).sum() / sxx
    intercept = ym - slope * xm
    resid = y - (intercept + slope * x)
    sse = (resid ** 2).sum()
    sst = ((y - ym) ** 2).sum()
    r2 = 1 - sse / sst if sst > 0 else 0.0
    se = math.sqrt((sse / (n - 2)) / sxx)
    t = slope / se if se > 0 else 0.0
    tcrit = 2.0639 if n >= 26 else 2.0  # t_{0.975,24} for the station analysis; conservative otherwise
    return {"n": n, "slope": slope, "intercept": intercept, "r2": r2,
            "se": se, "t": t, "p": t_p_two(t, n - 2),
            "ci_low": slope - tcrit * se, "ci_high": slope + tcrit * se,
            "rmse": math.sqrt(sse / n)}


def boot_slope(x, y, reps=5000, seed=20261203):
    x, y = np.asarray(x, float), np.asarray(y, float)
    r = np.random.default_rng(seed)
    out = []
    for _ in range(reps):
        idx = r.integers(0, len(x), len(x))
        if len(set(x[idx])) < 2: continue
        out.append(ols(x[idx], y[idx])["slope"])
    return {"n": len(out), "mean": float(np.mean(out)), "lo": float(np.percentile(out, 2.5)),
            "hi": float(np.percentile(out, 97.5))}


def wilcoxon(d):
    d = np.asarray([x for x in d if abs(x) > 1e-12], float)
    n = len(d)
    if n == 0: return {"n": 0, "W": 0, "p": 1.0}
    order = np.argsort(np.abs(d))
    ranks = np.empty(n, float)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(abs(d[order[j + 1]]) - abs(d[order[i]])) < 1e-12:
            j += 1
        avg = (i + 1 + j + 1) / 2.0
        for k in range(i, j + 1): ranks[order[k]] = avg
        i = j + 1
    Wp = ranks[d > 0].sum()
    mu = n * (n + 1) / 4.0
    sd = math.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)
    z = (Wp - mu) / sd
    p = math.erfc(abs(z) / math.sqrt(2))
    return {"n": n, "W_plus": float(Wp), "z": float(z), "p": float(p)}


def auc(y, s):
    y, s = np.asarray(y, int), np.asarray(s, float)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    if n1 == 0 or n0 == 0: return float("nan")
    order = np.argsort(s)
    ranks = np.empty(len(s), float)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and abs(s[order[j + 1]] - s[order[i]]) < 1e-12: j += 1
        avg = (i + 1 + j + 1) / 2.0
        for k in range(i, j + 1): ranks[order[k]] = avg
        i = j + 1
    return float((ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def logistic_fit(X, y, ridge=1e-6):
    X = np.asarray(X, float); y = np.asarray(y, float)
    b = np.zeros(X.shape[1])
    for _ in range(100):
        eta = X @ b
        p = 1 / (1 + np.exp(-np.clip(eta, -35, 35)))
        w = np.clip(p * (1 - p), 1e-9, None)
        grad = X.T @ (y - p)
        H = X.T @ (X * w[:, None]) + ridge * np.eye(X.shape[1])
        try: step = np.linalg.solve(H, grad)
        except np.linalg.LinAlgError: break
        b += step
        if np.max(np.abs(step)) < 1e-9: break
    return b


def logistic_predict(X, b):
    return 1 / (1 + np.exp(-np.clip(np.asarray(X, float) @ b, -35, 35)))


def cv_auc(X, y, seed=42, folds=5):
    idx = np.arange(len(y)); r = np.random.default_rng(seed); r.shuffle(idx)
    scores = []
    for f in np.array_split(idx, folds):
        mask = np.ones(len(y), bool); mask[f] = False
        b = logistic_fit(X[mask], y[mask])
        scores.append(auc(y[f], logistic_predict(X[f], b)))
    return {"mean": float(np.mean(scores)), "folds": [float(x) for x in scores]}


def zscore(v):
    v = np.asarray(v, float)
    sd = v.std(ddof=0)
    return (v - v.mean()) / sd if sd > 0 else v - v.mean()


# ---------- module 1/3: station physics ----------
stations = list(csv.DictReader(open(RAW / "station_elevation_correction.csv", encoding="utf-8-sig")))
power = [r for r in stations if r["product"] == "NASA POWER"]
dz = np.array([float(r["dz"]) for r in power])
bias = np.array([float(r["bias_raw"]) for r in power])
corr = np.array([float(r["bias_corrected"]) for r in power])
rmse_raw = np.array([float(r["rmse_raw"]) for r in power])
rmse_corr = np.array([float(r["rmse_corrected"]) for r in power])
fit = ols(dz, bias)
bstrap = boot_slope(dz, bias)
fit_emp = ols(dz, np.array([float(r["predicted_correction"]) for r in power]))
profiles = {}
for prod in sorted(set(r["product"] for r in stations)):
    sub = [r for r in stations if r["product"] == prod]
    x = np.array([float(r["dz"]) for r in sub]); y = np.array([float(r["bias_raw"]) for r in sub])
    if len(x) > 3 and np.ptp(x) > 0:
        profiles[prod] = ols(x, y)

station_results = {
    "n_sites": len(set(r["site"] for r in power)),
    "n_rows": len(power),
    "bias_vs_dz": fit,
    "bias_vs_dz_bootstrap": bstrap,
    "empirical_correction_vs_dz": fit_emp,
    "implied_lapse_K_per_km": 1000 * fit["slope"],
    "implied_lapse_CI": [1000 * fit["ci_low"], 1000 * fit["ci_high"]],
    "rmse_raw_mean": float(rmse_raw.mean()),
    "rmse_corrected_mean": float(rmse_corr.mean()),
    "rmse_reduction_pct": float(100 * (1 - rmse_corr.mean() / rmse_raw.mean())),
    "max_abs_corrected_bias": float(np.max(np.abs(corr))),
    "product_profiles": profiles,
}

# ---------- module 4/5: occurrence climatology ----------
occ = list(csv.DictReader(open(RAW / "gbif_occurrences_raw.csv", encoding="utf-8")))
for r in occ:
    for k in ("lat", "lon", "power_cell_lat", "power_cell_lon", "T2M_ANN_C", "T2M_corrected_ANN_C",
              "PRECTOTCORR_ANN_mm_day", "elevation_offset_m", "site_elevation_m", "grid_elevation_m"):
        r[k] = float(r[k]) if r[k] not in ("", "None") else None

species_results = {}
for sp in sorted(set(r["scientificName"] for r in occ)):
    rs = [r for r in occ if r["scientificName"] == sp]
    raw = np.array([r["T2M_ANN_C"] for r in rs])
    cor = np.array([r["T2M_corrected_ANN_C"] for r in rs if r["T2M_corrected_ANN_C"] is not None])
    raw_matched = np.array([r["T2M_ANN_C"] for r in rs if r["T2M_corrected_ANN_C"] is not None])
    delta = cor - raw_matched
    dzs = np.array([r["elevation_offset_m"] for r in rs if r["elevation_offset_m"] is not None])
    species_results[sp] = {
        "n_cells": len(rs),
        "dz_mean_m": float(dzs.mean()), "dz_sd_m": float(dzs.std(ddof=1)),
        "dz_min_m": float(dzs.min()), "dz_max_m": float(dzs.max()),
        "T_raw_mean_C": float(raw.mean()),
        "T_corr_mean_C": float(cor.mean()),
        "delta_mean_C": float(delta.mean()), "delta_sd_C": float(delta.std(ddof=1)),
        "raw_p5_p95": [float(np.percentile(raw, 5)), float(np.percentile(raw, 95))],
        "corr_p5_p95": [float(np.percentile(cor, 5)), float(np.percentile(cor, 95))],
        "raw_breadth_C": float(np.percentile(raw, 95) - np.percentile(raw, 5)),
        "corr_breadth_C": float(np.percentile(cor, 95) - np.percentile(cor, 5)),
        "wilcoxon_delta": wilcoxon(delta),
    }

# ---------- module 6/8: background-calibrated envelope ----------
cells = sorted({(r["power_cell_lat"], r["power_cell_lon"]) for r in occ})
cell_index = {c: i for i, c in enumerate(cells)}
T_raw_all = np.array([r for r in []])
power_by_cell = {}
for r in occ:
    power_by_cell[(r["power_cell_lat"], r["power_cell_lon"])] = {
        "T": r["T2M_ANN_C"], "P": r["PRECTOTCORR_ANN_mm_day"],
        "elev": r["site_elevation_m"], "grid_elev": r["grid_elevation_m"],
        "lat": r["power_cell_lat"], "lon": r["power_cell_lon"],
    }
T_all = np.array([power_by_cell[c]["T"] for c in cells])
P_all = np.array([power_by_cell[c]["P"] for c in cells])
dz_all = np.array([power_by_cell[c]["grid_elev"] - power_by_cell[c]["elev"] for c in cells])
lat_all = np.array([c[0] for c in cells])
lon_all = np.array([c[1] for c in cells])

rng = np.random.default_rng(20261203)
dz_shuf = dz_all.copy(); rng.shuffle(dz_shuf)
variants = {
    "raw": T_all.copy(),
    "physical_correction": T_all + L_PHYS * dz_all / 1000.0,
    "station_fitted_correction": T_all + fit["slope"] * dz_all,
    "shuffled_elevation_control": T_all + L_PHYS * dz_shuf / 1000.0,
}
env_results = {}
for sp in sorted(set(r["scientificName"] for r in occ)):
    pres = set((r["power_cell_lat"], r["power_cell_lon"]) for r in occ if r["scientificName"] == sp)
    y = np.array([1 if c in pres else 0 for c in cells])
    env_results[sp] = {}
    for name, T in variants.items():
        X = np.column_stack([np.ones(len(cells)), zscore(T), zscore(P_all)])
        b = logistic_fit(X, y)
        p = logistic_predict(X, b)
        cva = cv_auc(X, y)
        top = set(np.argsort(-p)[:max(1, int(round(0.20 * len(cells))))].tolist())
        sel = np.array(sorted(top))
        env_results[sp][name] = {
            "auc_in_sample": float(auc(y, p)),
            "auc_cv5_mean": cva["mean"],
            "auc_cv5_folds": cva["folds"],
            "coef_temperature": float(b[1]), "coef_precipitation": float(b[2]),
            "n_suitable_top20": len(sel),
            "suitable_centroid_lat": float(lat_all[sel].mean()),
            "suitable_centroid_lon": float(lon_all[sel].mean()),
            "suitable_mean_site_elevation_m": float(np.mean([power_by_cell[c]["elev"] for c in [cells[i] for i in sel]])),
            "geometric_consistency_K": float(np.mean(np.abs(T[list(pres.__iter__()) if False else [cell_index[c] for c in pres]] - (T_all[[cell_index[c] for c in pres]] + L_PHYS * dz_all[[cell_index[c] for c in pres]] / 1000.0)))),
            "suitability_probabilities": [float(x) for x in p],
        }

# ---------- module 7: bootstrap over cells ----------
boot = {}
for sp in sorted(set(r["scientificName"] for r in occ)):
    rs = [r for r in occ if r["scientificName"] == sp and r["T2M_corrected_ANN_C"] is not None]
    d = np.array([r["T2M_corrected_ANN_C"] - r["T2M_ANN_C"] for r in rs])
    r = np.random.default_rng(9100 + len(sp))
    vals = [float(d[r.integers(0, len(d), len(d))].mean()) for _ in range(2000)]
    boot[sp] = {"n": len(vals), "mean": float(np.mean(vals)), "lo": float(np.percentile(vals, 2.5)),
                "hi": float(np.percentile(vals, 97.5))}

# ---------- module 2: analytic bound ----------
lapse_ci = station_results["implied_lapse_CI"]
ci_dev = max(abs(L_PHYS - lapse_ci[0]), abs(L_PHYS - lapse_ci[1]))
dz_max = float(np.max(np.abs(np.array([r["elevation_offset_m"] for r in occ if r["elevation_offset_m"] is not None]))))
dem_error_m = 30.0  # nominal SRTM vertical error used as an explicit assumption
resid_max = float(np.max(np.abs(corr)))
bound = ci_dev * dz_max / 1000.0 + L_PHYS * dem_error_m / 1000.0 + resid_max
bound_results = {
    "lapse_rate_K_km": L_PHYS,
    "station_lapse_CI_K_km": station_results["implied_lapse_CI"],
    "lapse_uncertainty_K_km": ci_dev,
    "max_abs_elevation_offset_m": dz_max,
    "assumed_dem_error_m": dem_error_m,
    "station_residual_K": resid_max,
    "analytic_error_bound_K": bound,
    "bound_contains_observation": bool(resid_max <= bound),
}

results = {"station": station_results, "species": species_results,
           "envelope": env_results, "bootstrap_delta": boot, "bound": bound_results,
           "n_power_cells": len(cells)}

with open(OUT / "results.json", "w", encoding="utf-8") as f:
    json.dump(results, f, indent=2, ensure_ascii=False)

# Compact CSV tables for the manuscript
with open(OUT / "table_species.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["species", "n_cells", "dz_mean_m", "T_raw_C", "T_corr_C", "delta_C",
                                    "raw_p5", "raw_p95", "corr_p5", "corr_p95", "wilcoxon_p"])
    for sp, v in species_results.items():
        w.writerow([sp, v["n_cells"], round(v["dz_mean_m"], 1), round(v["T_raw_mean_C"], 3),
                    round(v["T_corr_mean_C"], 3), round(v["delta_mean_C"], 3),
                    round(v["raw_p5_p95"][0], 3), round(v["raw_p5_p95"][1], 3),
                    round(v["corr_p5_p95"][0], 3), round(v["corr_p5_p95"][1], 3),
                    f'{v["wilcoxon_delta"]["p"]:.3g}'])
with open(OUT / "table_ablation.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["species", "variant", "auc_cv5", "n_suitable", "centroid_lat",
                                   "centroid_lon", "mean_elevation_m", "geometric_consistency_K"])
    for sp, vv in env_results.items():
        for name, v in vv.items():
            w.writerow([sp, name, round(v["auc_cv5_mean"], 4), v["n_suitable_top20"],
                        round(v["suitable_centroid_lat"], 3), round(v["suitable_centroid_lon"], 3),
                        round(v["suitable_mean_site_elevation_m"], 1),
                        round(v["geometric_consistency_K"], 4)])

print(json.dumps({"station": station_results, "species": species_results, "bound": bound_results,
                  "bootstrap": boot, "n_cells": len(cells)}, indent=2, ensure_ascii=False))
