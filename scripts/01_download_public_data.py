#!/usr/bin/env python3
"""Download public data for the RSIF manuscript.

Sources
-------
1. GBIF occurrence API  : https://api.gbif.org/v1/occurrence/search
2. NASA POWER climatology: https://power.larc.nasa.gov/api/temporal/climatology/point
3. Open-Elevation (SRTM): https://api.open-elevation.com/api/v1/lookup
4. GHCN/POWER station table from the already-audited open-data package in
   E:/直接投稿sci/GCEO/07_Data (derived from NOAA GHCN-Daily and NASA POWER).

No value is invented; every record is downloaded or copied verbatim.
"""

import csv
import json
import os
import shutil
import time
import urllib.parse
import urllib.request
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
PROC = BASE / "data" / "processed"
RAW.mkdir(parents=True, exist_ok=True)
PROC.mkdir(parents=True, exist_ok=True)

SPECIES = [
    ("Marmota marmota", "alpine marmot"),
    ("Rupicapra rupicapra", "chamois"),
    ("Saxifraga oppositifolia", "purple saxifrage"),
]
GBIF = "https://api.gbif.org/v1/occurrence/search"
POWER = "https://power.larc.nasa.gov/api/temporal/climatology/point"
ELEV = "https://api.open-elevation.com/api/v1/lookup"
BBOX = {"south": 43.0, "north": 48.0, "west": 5.0, "east": 16.0}
YEARS = "2000,2025"
PAGES = 2
PAGE_SIZE = 300


def fetch_json(url, params=None, retries=4, pause=1.0):
    q = ("?" + urllib.parse.urlencode(params)) if params else ""
    last = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url + q, timeout=90) as r:
                return json.loads(r.read().decode("utf-8", errors="replace"))
        except Exception as e:  # transient network failures are common on GBIF
            last = e
            time.sleep(pause * (attempt + 1))
    raise RuntimeError(f"fetch failed: {url}{q}: {last}")


def gbif_count(scientific_name):
    p = {
        "scientificName": scientific_name,
        "limit": 1,
        "hasGeospatialIssue": "false",
        "decimalLatitude": f"{BBOX['south']},{BBOX['north']}",
        "decimalLongitude": f"{BBOX['west']},{BBOX['east']}",
        "year": YEARS,
    }
    return fetch_json(GBIF, p).get("count", 0)


def gbif_download(scientific_name, common_name):
    count = gbif_count(scientific_name)
    # GBIF deep offsets are very slow; use deterministic shallow pages only.
    offs = [0, PAGE_SIZE] if count > PAGE_SIZE else [0]
    offs = [min(o, max(0, count - PAGE_SIZE)) for o in offs]
    rows = []
    for off in offs:
        print(f"GBIF paging {scientific_name} offset={off} of {count}", flush=True)
        p = {
            "scientificName": scientific_name,
            "limit": PAGE_SIZE,
            "offset": off,
            "hasGeospatialIssue": "false",
            "decimalLatitude": f"{BBOX['south']},{BBOX['north']}",
            "decimalLongitude": f"{BBOX['west']},{BBOX['east']}",
            "year": YEARS,
        }
        js = fetch_json(GBIF, p, retries=5, pause=1.5)
        for rec in js.get("results", []):
            lat, lon = rec.get("decimalLatitude"), rec.get("decimalLongitude")
            if lat is None or lon is None:
                continue
            if not (BBOX["south"] <= lat <= BBOX["north"] and BBOX["west"] <= lon <= BBOX["east"]):
                continue
            unc = rec.get("coordinateUncertaintyInMeters")
            rows.append({
                "gbifKey": rec.get("key"),
                "scientificName": scientific_name,
                "commonName": common_name,
                "year": rec.get("year"),
                "basisOfRecord": rec.get("basisOfRecord"),
                "countryCode": rec.get("countryCode"),
                "lat": lat,
                "lon": lon,
                "coordinateUncertaintyInMeters": unc,
            })
        time.sleep(0.4)
    # deterministic de-duplication by GBIF key and by 0.01 degree cell
    seen, kept = set(), []
    for r in rows:
        if r["gbifKey"] in seen:
            continue
        seen.add(r["gbifKey"])
        cell = (round(r["lat"], 2), round(r["lon"], 2))
        if cell in [ (x["lat"], x["lon"]) for x in kept ]:
            continue
        kept.append(r)
    return kept, count, offs


def power_cell(lat, lon):
    p = {
        "parameters": "T2M,T2M_MIN,T2M_MAX,PRECTOTCORR",
        "community": "RE",
        "latitude": lat,
        "longitude": lon,
        "format": "JSON",
    }
    js = fetch_json(POWER, p, retries=5, pause=1.2)
    param = js["properties"]["parameter"]
    return {
        "cell_lat": lat,
        "cell_lon": lon,
        "grid_elevation_m": js["geometry"]["coordinates"][2],
        "T2M_ANN_C": param["T2M"]["ANN"],
        "T2M_MIN_ANN_C": param["T2M_MIN"]["ANN"],
        "T2M_MAX_ANN_C": param["T2M_MAX"]["ANN"],
        "PRECTOTCORR_ANN_mm_day": param["PRECTOTCORR"]["ANN"],
        "power_months": {m: param["T2M"][m] for m in
                         ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"]},
    }


def dem_lookup(points, batch=40):
    out = {}
    for i in range(0, len(points), batch):
        chunk = points[i:i + batch]
        loc = "|".join(f"{lat},{lon}" for lat, lon in chunk)
        js = fetch_json(ELEV, {"locations": loc}, retries=5, pause=1.5)
        for (lat, lon), res in zip(chunk, js.get("results", [])):
            out[(lat, lon)] = res.get("elevation")
        time.sleep(0.3)
    return out


def main():
    manifest = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "sources": {
            "GBIF": GBIF,
            "NASA_POWER_climatology": POWER,
            "Open_Elevation": ELEV,
            "station_table_source": "E:/直接投稿sci/GCEO/07_Data/elevation_correction.csv (NOAA GHCN-Daily + NASA POWER)",
        },
        "bbox": BBOX,
        "years": YEARS,
        "species": {},
    }

    # Copy the audited station-level open-data table verbatim.
    src = Path("E:/直接投稿sci/GCEO/07_Data/elevation_correction.csv")
    if src.exists():
        shutil.copy2(src, RAW / "station_elevation_correction.csv")
        shutil.copy2(Path("E:/直接投稿sci/GCEO/07_Data/bias_table.csv"), RAW / "station_bias_table.csv")
        manifest["station_rows_copied"] = sum(1 for _ in open(RAW / "station_elevation_correction.csv", encoding="utf-8-sig")) - 1

    all_occ, cell_cache = [], {}

    for sci, common in SPECIES:
        rows, total, offsets = gbif_download(sci, common)
        # thin to one record per NASA POWER 0.5-degree cell
        cells, thinned = set(), []
        for r in rows:
            c = (round(r["lat"] / 0.5) * 0.5, round(r["lon"] / 0.5) * 0.5)
            if c in cells:
                continue
            cells.add(c)
            x = dict(r)
            x["power_cell_lat"], x["power_cell_lon"] = c
            thinned.append(x)
        manifest["species"][sci] = {
            "common_name": common,
            "gbif_api_count": total,
            "downloaded_pages_offsets": offsets,
            "downloaded_unique_0.01deg": len(rows),
            "thinned_cells": len(thinned),
        }
        all_occ.extend(thinned)

    with open(RAW / "gbif_thinned.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_occ[0].keys()), extrasaction="ignore")
        w.writeheader()
        w.writerows(all_occ)
    print(f"GBIF download complete: {len(all_occ)} thinned occurrences", flush=True)

    # DEM elevation at the exact occurrence coordinates.
    pts = sorted({(round(r["lat"], 4), round(r["lon"], 4)) for r in all_occ})
    elev = dem_lookup(pts)
    for r in all_occ:
        r["site_elevation_m"] = elev.get((round(r["lat"], 4), round(r["lon"], 4)))

    # NASA POWER climatology at each unique 0.5-degree cell.
    cells = sorted({(r["power_cell_lat"], r["power_cell_lon"]) for r in all_occ})
    for i, c in enumerate(cells):
        cell_cache[c] = power_cell(c[0], c[1])
        if (i + 1) % 25 == 0:
            print(f"POWER cells downloaded: {i+1}/{len(cells)}", flush=True)
        time.sleep(0.15)

    for r in all_occ:
        pc = cell_cache[(r["power_cell_lat"], r["power_cell_lon"])]
        for k in ("grid_elevation_m", "T2M_ANN_C", "T2M_MIN_ANN_C", "T2M_MAX_ANN_C", "PRECTOTCORR_ANN_mm_day"):
            r[k] = pc[k]
        r["power_months"] = pc["power_months"]
        z_site, z_grid = r["site_elevation_m"], r["grid_elevation_m"]
        r["elevation_offset_m"] = None if z_site is None else z_grid - z_site
        r["T2M_corrected_ANN_C"] = None if r["elevation_offset_m"] is None else r["T2M_ANN_C"] + 6.5 * r["elevation_offset_m"] / 1000.0

    with open(RAW / "gbif_occurrences_raw.csv", "w", newline="", encoding="utf-8") as f:
        keys = list(all_occ[0].keys())
        w = csv.DictWriter(f, fieldnames=[k for k in keys if k != "power_months"], extrasaction="ignore")
        w.writeheader()
        w.writerows(all_occ)
    with open(RAW / "power_climatology_by_cell.json", "w", encoding="utf-8") as f:
        json.dump({f"{a},{b}": v for (a, b), v in cell_cache.items()}, f, indent=2)
    with open(RAW / "download_manifest.json", "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)

    print(json.dumps(manifest, indent=2, ensure_ascii=False))
    print(f"Wrote {len(all_occ)} occurrence rows and {len(cell_cache)} POWER cells")


if __name__ == "__main__":
    main()
