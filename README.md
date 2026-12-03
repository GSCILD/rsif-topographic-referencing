# Topographic referencing of coarse-grid temperature

Research data and code for the manuscript *A topographic referencing operator reveals systematic climatic-niche bias in coarse-grid temperature data*, submitted to Journal of the Royal Society Interface.

## Public archive

The complete deposit is publicly accessible at
https://github.com/GSCILD/rsif-topographic-referencing
with per-file SHA-256 checksums in `MANIFEST.json`.

## Contents

- `data/raw/` — original downloaded public data and station tables
- `data/processed/` — analysis outputs, numerical results and manuscript tables
- `scripts/` — download, analysis, figure-generation and HTML-conversion scripts
- `figures/` — seven SVG figures

## Data sources

| Source | Endpoint / file | Access date |
|---|---|---|
| GBIF occurrence API | https://api.gbif.org/v1/occurrence/search | 2026-12-03 |
| NASA POWER climatology | https://power.larc.nasa.gov/api/temporal/climatology/point | 2026-12-03 |
| Open-Elevation / SRTM | https://api.open-elevation.com/api/v1/lookup | 2026-12-03 |
| GHCN-Daily + POWER station table | derived from `E:/直接投稿sci/GCEO/07_Data/elevation_correction.csv` | audited 2026-11-28 |

See `download_manifest.json` and `MANIFEST.json` for exact parameters, checksums and timestamps.

## Reproduce

```bash
python3 scripts/01_download_public_data.py
python3 scripts/02_analysis.py
python3 scripts/03_figures.py
```

Environment: Python 3.13.12, NumPy 2.5.5. All random seeds are fixed in the scripts.

## Key result

At 26 stations the NASA POWER temperature bias varied with grid-minus-station elevation offset at 6.359 K/km (95% CI 5.200–7.518; R² = 0.842; p = 4.11e-11). Referencing reduced mean RMSE from 2.825 to 2.006 K. Across 198 GBIF occurrence cells, mean occupied-cell temperature shifted by −2.245 K (marmot), −0.970 K (chamois), and −3.496 K (purple saxifrage).

## Licence

Code: MIT. Data and figures: CC BY 4.0. See `LICENSE` and `DATA_LICENSE.md`.

## Citation

Please cite the manuscript and this repository. See `CITATION.cff`.
