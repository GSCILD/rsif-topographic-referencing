#!/usr/bin/env python3
"""Generate manuscript figures as standalone SVG (pure standard library)."""

import csv, json, math
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
PROC = BASE / "data" / "processed"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)
R = json.loads((PROC / "results.json").read_text(encoding="utf-8"))
stations = list(csv.DictReader(open(RAW / "station_elevation_correction.csv", encoding="utf-8-sig")))
power = [r for r in stations if r["product"] == "NASA POWER"]
occ = list(csv.DictReader(open(RAW / "gbif_occurrences_raw.csv", encoding="utf-8")))
for r in occ:
    for k in ("lat", "lon", "power_cell_lat", "power_cell_lon", "T2M_ANN_C", "T2M_corrected_ANN_C",
              "elevation_offset_m", "site_elevation_m", "grid_elevation_m"):
        r[k] = float(r[k]) if r[k] not in ("", "None") else None

INK, MUTED, BLUE, RED, GREEN, GREY = "#1b1b1b", "#5b6470", "#2b6cb0", "#c0392b", "#2f855a", "#a0aec0"
FONT = "Helvetica,Arial,sans-serif"


def svg(w, h, title, subtitle=""):
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
         f'<rect width="{w}" height="{h}" fill="white"/>',
         f'<text x="30" y="30" font-family="{FONT}" font-size="16" font-weight="bold" fill="{INK}">{title}</text>']
    if subtitle:
        s.append(f'<text x="30" y="50" font-family="{FONT}" font-size="11" fill="{MUTED}">{subtitle}</text>')
    return s


def txt(s, x, y, t, size=11, fill=INK, anchor="start", weight=""):
    s.append(f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FONT}" font-size="{size}" '
             f'fill="{fill}" text-anchor="{anchor}" {weight}>{t}</text>')


def line(s, x1, y1, x2, y2, color=INK, width=1.4, dash=""):
    d = f'stroke-dasharray="{dash}"' if dash else ""
    s.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
             f'stroke="{color}" stroke-width="{width}" {d}/>')


def circle(s, x, y, r, fill, opacity=1, stroke="none"):
    s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{fill}" fill-opacity="{opacity}" stroke="{stroke}"/>')


def axes(s, x0, y0, x1, y1, xlabel, ylabel, xticks, yticks, xfmt=lambda x: str(x), yfmt=lambda y: str(y)):
    line(s, x0, y1, x1, y1, INK)
    line(s, x0, y0, x0, y1, INK)
    for xv, lab in xticks:
        line(s, xv, y1, xv, y1 + 5, INK)
        txt(s, xv, y1 + 18, lab, 10, MUTED, "middle")
    for yv, lab in yticks:
        line(s, x0 - 5, yv, x0, yv, INK)
        txt(s, x0 - 9, yv + 3, lab, 10, MUTED, "end")
    txt(s, (x0 + x1) / 2, y1 + 38, xlabel, 11, INK, "middle")
    txt(s, x0 - 48, (y0 + y1) / 2, ylabel, 11, INK, "middle")


def save(s, name):
    s.append("</svg>")
    (FIG / name).write_text("\n".join(s), encoding="utf-8")
    print("wrote", name)


# ---------- Fig. 1 station bias ----------
s = svg(760, 460, "Figure 1. Geometric bias at ground stations",
        "NASA POWER bias (station minus model) versus grid-cell minus station elevation; 26 GHCN-Daily sites")
x0, y0, x1, y1 = 85, 75, 720, 385
dx = [float(r["dz"]) for r in power]
by = [float(r["bias_raw"]) for r in power]
ac = [float(r["bias_corrected"]) for r in power]
xmin, xmax = -1500, 900
ymin, ymax = -9, 8
sx = lambda v: x0 + (v - xmin) / (xmax - xmin) * (x1 - x0)
sy = lambda v: y1 - (v - ymin) / (ymax - ymin) * (y1 - y0)
xt = [(sx(v), str(v)) for v in (-1500, -1000, -500, 0, 500, 900)]
yt = [(sy(v), f"{v:g}") for v in (-8, -4, 0, 4, 8)]
axes(s, x0, y0, x1, y1, "Grid elevation − station elevation (m)", "Temperature bias (K)", xt, yt)
b = R["station"]["bias_vs_dz"]
line(s, sx(xmin), sy(b["intercept"] + b["slope"] * xmin), sx(xmax), sy(b["intercept"] + b["slope"] * xmax), BLUE, 2)
line(s, x0, sy(0), x1, sy(0), GREY, 1, "4 4")
for xv, yv in zip(dx, by): circle(s, sx(xv), sy(yv), 4.5, BLUE, 0.85)
for xv, yv in zip(dx, ac): circle(s, sx(xv), sy(yv), 4.0, RED, 0.85)
txt(s, 560, 92, "● raw bias     ● after referencing", 11, INK)
txt(s, 560, 110, f"slope {b['slope']*1000:.2f} K/km; R² = {b['r2']:.3f}", 11, BLUE)
txt(s, 560, 128, f"bootstrap 95% CI {R['station']['bias_vs_dz_bootstrap']['lo']*1000:.2f}–{R['station']['bias_vs_dz_bootstrap']['hi']*1000:.2f}", 10, MUTED)
save(s, "Fig1_station_bias.svg")

# ---------- Fig. 2 schematic ----------
s = svg(760, 400, "Figure 2. Topographic referencing operator",
        "The product reports the cell terrain; the observation refers to the ground point")
# left terrain
line(s, 60, 300, 200, 150, INK, 2); line(s, 200, 150, 340, 280, INK, 2)
line(s, 60, 300, 340, 300, GREY, 1)
circle(s, 130, 240, 6, BLUE); circle(s, 270, 205, 6, RED)
txt(s, 130, 262, "station zₛ", 11, BLUE, "middle")
txt(s, 270, 227, "grid z𝓰", 11, RED, "middle")
txt(s, 200, 330, "Δz = z𝓰 − zₛ", 13, INK, "middle", 'font-weight="bold"')
# arrow
line(s, 370, 200, 490, 200, INK, 2)
s.append('<path d="M485 192 L500 200 L485 208 Z" fill="#1b1b1b"/>')
txt(s, 430, 180, "C_λ", 14, INK, "middle", 'font-weight="bold"')
# right equation panel
s.append(f'<rect x="515" y="110" width="215" height="180" rx="8" fill="#f7fafc" stroke="{GREY}"/>')
txt(s, 622, 145, "Reference to ground", 13, INK, "middle", 'font-weight="bold"')
txt(s, 530, 180, "Tₛ = T𝓰 + λ·Δz/1000", 14, BLUE, "start")
txt(s, 530, 210, "T𝓰 = Tₛ − λ·Δz/1000", 14, BLUE, "start")
txt(s, 530, 240, "log|det J| = 0", 13, GREEN, "start")
txt(s, 530, 266, "λ = 6.5 K km⁻¹", 12, MUTED, "start")
txt(s, 622, 325, "Constructive inverse; distortion bounded by lapse spread + DEM error", 11, MUTED, "middle")
save(s, "Fig2_operator.svg")

# ---------- Fig. 3 elevation offsets ----------
s = svg(760, 390, "Figure 3. Occurrence-point elevation offsets",
        "GBIF occurrences thinned to NASA POWER 0.5° cells; site elevation from SRTM")
x0, x1 = 110, 700
species = sorted(R["species"])
ypos = {sp: 100 + i * 85 for i, sp in enumerate(species)}
xmin, xmax = -1800, 1400
sx = lambda v: x0 + (v - xmin) / (xmax - xmin) * (x1 - x0)
for v in (-1500, -1000, -500, 0, 500, 1000):
    line(s, sx(v), 70, sx(v), 335, "#edf2f7", 1)
    txt(s, sx(v), 355, str(v), 10, MUTED, "middle")
txt(s, (x0 + x1) / 2, 380, "Grid elevation − site elevation (m)", 11, INK, "middle")
for sp in species:
    v = R["species"][sp]; y = ypos[sp]
    txt(s, 100, y + 4, sp.replace("Marmota ", "M. ").replace("Rupicapra ", "R. ").replace("Saxifraga ", "S. "), 11, INK, "end")
    rs = [r for r in occ if r["scientificName"] == sp]
    for j, r in enumerate(rs):
        yy = y + ((j % 7) - 3) * 5
        circle(s, sx(r["elevation_offset_m"]), yy, 2.3, BLUE, 0.45)
    line(s, sx(v["dz_mean_m"] - v["dz_sd_m"]), y, sx(v["dz_mean_m"] + v["dz_sd_m"]), y, RED, 3)
    circle(s, sx(v["dz_mean_m"]), y, 5, RED)
    txt(s, sx(v["dz_mean_m"]), y - 18, f"mean {v['dz_mean_m']:.0f} m", 10, RED, "middle")
save(s, "Fig3_elevation_offsets.svg")

# ---------- Fig. 4 niche descriptors ----------
s = svg(760, 430, "Figure 4. Niche-temperature displacement",
        "Annual mean temperature at occupied cells before and after topographic referencing")
x0, y0, x1, y1 = 90, 75, 720, 370
ymin, ymax = -7, 15
sy = lambda v: y1 - (v - ymin) / (ymax - ymin) * (y1 - y0)
line(s, x0, sy(0), x1, sy(0), GREY, 1, "4 4")
for v in (-5, 0, 5, 10, 15):
    line(s, x0, sy(v), x1, sy(v), "#edf2f7", 1); txt(s, x0 - 9, sy(v) + 3, str(v), 10, MUTED, "end")
txt(s, 35, (y0 + y1) / 2, "Annual mean temperature (°C)", 11, INK, "middle")
for i, sp in enumerate(species):
    v = R["species"][sp]; cx = 190 + i * 210
    for j, (label, mean, p5, p95, col) in enumerate([
            ("raw", v["T_raw_mean_C"], v["raw_p5_p95"][0], v["raw_p5_p95"][1], BLUE),
            ("corrected", v["T_corr_mean_C"], v["corr_p5_p95"][0], v["corr_p5_p95"][1], RED)]):
        xx = cx + (j - 0.5) * 70
        line(s, xx, sy(p5), xx, sy(p95), col, 2)
        line(s, xx - 16, sy(p5), xx + 16, sy(p5), col, 1.5)
        line(s, xx - 16, sy(p95), xx + 16, sy(p95), col, 1.5)
        s.append(f'<rect x="{xx-18:.1f}" y="{sy(mean+1.5):.1f}" width="36" height="{sy(mean-1.5)-sy(mean+1.5):.1f}" fill="{col}" fill-opacity="0.25" stroke="{col}"/>')
        line(s, xx - 18, sy(mean), xx + 18, sy(mean), col, 2)
        txt(s, xx, sy(p5) - 8, f"{p5:.1f}", 9, MUTED, "middle")
        txt(s, xx, sy(p95) + 14, f"{p95:.1f}", 9, MUTED, "middle")
    txt(s, cx, 392, sp.replace("Marmota ", "M. ").replace("Rupicapra ", "R. ").replace("Saxifraga ", "S. "), 11, INK, "middle")
    txt(s, cx, 410, f"Δ = {v['delta_mean_C']:.2f} K", 11, RED, "middle", 'font-weight="bold"')
txt(s, 550, 92, "● raw POWER   ● referenced", 11, INK)
save(s, "Fig4_niche_temperature.svg")

# ---------- Fig. 5 suitability map for S. oppositifolia ----------
sp = "Saxifraga oppositifolia"
s = svg(900, 430, "Figure 5. Suitability centroid shifts",
        f"Background-calibrated envelope for {sp}; 99 POWER cells, top-20% suitable cells")
for panel, name in enumerate(["raw", "physical_correction"]):
    ox = 40 + panel * 430
    x0, y0, x1, y1 = ox + 55, 80, ox + 390, 350
    lonmin, lonmax, latmin, latmax = 5, 16, 43, 48
    sx = lambda v: x0 + (v - lonmin) / (lonmax - lonmin) * (x1 - x0)
    sy = lambda v: y1 - (v - latmin) / (latmax - latmin) * (y1 - y0)
    line(s, x0, y0, x0, y1, INK); line(s, x0, y1, x1, y1, INK)
    line(s, x1, y0, x1, y1, INK); line(s, x0, y0, x1, y0, INK)
    cells = sorted({(r["power_cell_lat"], r["power_cell_lon"]) for r in occ})
    probs = R["envelope"][sp][name]["suitability_probabilities"]
    for (lat, lon), p in zip(cells, probs):
        col = RED if p >= 0.5 else BLUE
        op = 0.25 + 0.75 * min(1, max(0, p))
        circle(s, sx(lon), sy(lat), 2 + 3 * p, col, op)
    clat = R["envelope"][sp][name]["suitable_centroid_lat"]
    clon = R["envelope"][sp][name]["suitable_centroid_lon"]
    cx, cy = sx(clon), sy(clat)
    line(s, cx - 9, cy, cx + 9, cy, GREEN, 2.5); line(s, cx, cy - 9, cx, cy + 9, GREEN, 2.5)
    txt(s, (x0 + x1) / 2, 375, "Uncorrected POWER" if name == "raw" else "Topographically referenced", 12, INK, "middle", 'font-weight="bold"')
    txt(s, (x0 + x1) / 2, 395, f"centroid {clat:.3f}°N, {clon:.3f}°E", 10, MUTED, "middle")
    txt(s, x0 + 6, y0 + 14, "48°N", 9, MUTED)
    txt(s, x1 - 6, y1 - 6, "16°E", 9, MUTED, "end")
save(s, "Fig5_suitability_maps.svg")

# ---------- Fig. 6 ablation ----------
s = svg(820, 430, "Figure 6. Component ablation",
        "Geometric-consistency error (left) and five-fold CV AUC (right) across correction variants")
variants = ["raw", "shuffled_elevation_control", "station_fitted_correction", "physical_correction"]
labels = ["no correction", "shuffled Δz", "station-fitted λ", "physical operator"]
colors = [GREY, "#805ad5", "#dd6b20", GREEN]
for panel, (key, ylabel) in enumerate([("geometric_consistency_K", "mean |ΔT − physical| (K)"),
                                       ("auc_cv5_mean", "five-fold CV AUC")]):
    ox = 60 + panel * 390
    x0, y0, x1, y1 = ox + 55, 80, ox + 350, 370
    vals = []
    for sp in species:
        for v in variants:
            vals.append(R["envelope"][sp][v][key])
    vmin, vmax = (0, max(vals) * 1.1) if key == "geometric_consistency_K" else (0.5, 0.9)
    sy = lambda v: y1 - (v - vmin) / (vmax - vmin) * (y1 - y0)
    axes(s, x0, y0, x1, y1, "variant", ylabel, [], [(v, f"{v:.1f}") for v in
         ([0, 1, 2, 3, 4, 5] if key == "geometric_consistency_K" else [0.5, 0.6, 0.7, 0.8, 0.9])])
    bw = (x1 - x0) / (len(variants) + 1)
    for i, (v, lab, col) in enumerate(zip(variants, labels, colors)):
        xs = [R["envelope"][sp][v][key] for sp in species]
        xx = x0 + bw * (i + 1)
        mean = sum(xs) / len(xs)
        s.append(f'<rect x="{xx-bw*0.3:.1f}" y="{sy(mean):.1f}" width="{bw*0.6:.1f}" height="{y1-sy(mean):.1f}" fill="{col}" fill-opacity="0.8"/>')
        txt(s, xx, y1 + 16, lab.replace(" ", "\n"), 8.5, MUTED, "middle")
        txt(s, xx, sy(mean) - 6, f"{mean:.2f}", 9, INK, "middle")
save(s, "Fig6_ablation.svg")

# ---------- Fig. 7 bootstrap CIs ----------
s = svg(760, 320, "Figure 7. Bootstrap uncertainty in niche displacement",
        "2000 cell-resampling replicates per species; 95% percentile intervals")
x0, x1 = 130, 690
lo, hi = -5.5, 0.5
sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
line(s, sx(0), 70, sx(0), 270, GREY, 1, "4 4")
txt(s, sx(0), 292, "0 K", 10, MUTED, "middle")
for i, sp in enumerate(species):
    v = R["bootstrap_delta"][sp]; y = 105 + i * 60
    txt(s, 120, y + 4, sp.replace("Marmota ", "M. ").replace("Rupicapra ", "R. ").replace("Saxifraga ", "S. "), 11, INK, "end")
    line(s, sx(v["lo"]), y, sx(v["hi"]), y, BLUE, 3)
    line(s, sx(v["lo"]), y - 6, sx(v["lo"]), y + 6, BLUE, 2)
    line(s, sx(v["hi"]), y - 6, sx(v["hi"]), y + 6, BLUE, 2)
    circle(s, sx(v["mean"]), y, 5, RED)
    txt(s, sx(v["hi"]) + 8, y + 4, f"{v['mean']:.2f} [{v['lo']:.2f}, {v['hi']:.2f}] K", 10, INK)
txt(s, (x0 + x1) / 2, 312, "Mean correction at occupied cells (K)", 11, INK, "middle")
save(s, "Fig7_bootstrap.svg")
