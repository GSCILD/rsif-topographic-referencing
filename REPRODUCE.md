# Reproduction protocol

1. Create a clean Python 3.13 environment and install NumPy 2.5.5.
2. Run the scripts in order:

```bash
python3 scripts/01_download_public_data.py
python3 scripts/02_analysis.py
python3 scripts/03_figures.py
```

3. Verify against `data/processed/results.json`:
   - station slope = 6.359169 K/km
   - R² = 0.842336
   - corrected RMSE = 2.006115 K
   - species mean ΔT = −2.245, −0.970, −3.496 K

Network access is required only for step 1. The raw CSV/JSON files are included so that steps 2–3 can be reproduced offline.

Fixed seeds: analysis 20261203; cross-validation 42; bootstrap 9100 + len(species).
