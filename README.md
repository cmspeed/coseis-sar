# ARIA COSEIS

Automated coseismic surface displacement for significant earthquakes worldwide.

ARIA COSEIS selects significant earthquakes from the USGS catalog and prepares displacement processing from satellite imagery that brackets each event:

- **SAR (Sentinel-1):** finds coseismic SLC pairs for every intersecting track and writes jobs for ISCE2 `topsApp` (interferometry and pixel offsets) on [HyP3](https://hyp3-docs.asf.alaska.edu), giving line-of-sight displacement.
- **Optical (Sentinel-2 / Landsat):** builds cloud-free pre- and post-event composites in Google Earth Engine and runs `autoRIFT` on them, giving 2-D horizontal displacement.

The examples below cover historic mode (past events). A separate forward mode runs automatically for new earthquakes; see [Forward mode](#forward-mode).

## Installation
```bash
git clone https://github.com/cmspeed/coseis-sar.git
cd coseis-sar
mamba env create -f environment.yml     # creates the `coseis-sar` env and installs this package
mamba activate coseis-sar
```
Without conda, `pip install -e .` installs the package and its core dependencies. Optional extras:
- `.[optical]`: Earth Engine, Cloud Storage, STAC. GDAL is best installed from conda.
- `.[forward]`: `next_pass`, used for overpass predictions.
- `.[test]`: test and lint tools.

Optical autoRIFT processing also needs `hyp3_autorift`.

## Quick start
Run commands from the repository root. `aria-coseis` and `python -m aria_coseis` are the same command.

### SAR: HyP3 job list for past earthquakes
```bash
# One day
python -m aria_coseis --historic --dates 2025-01-07 --pairing coseismic --job_list

# A date range (e.g. the whole Sentinel-1 era)
python -m aria_coseis --historic --dates 2014-10-01 2026-07-31 --pairing coseismic --job_list
```
Writes `outputs/jobs_list_<timestamp>.json`, ready to submit to HyP3, plus a summary of each event (`outputs/earthquake_info_<timestamp>.json`). Without `--job_list`, it writes per-pair topsApp parameters and a map of the intersecting frames instead.

### Optical: Sentinel-2 or Landsat with autoRIFT
```bash
# 1. Build pre/post-event composites in Earth Engine and download them to data/
python -m aria_coseis --historic --dates 2023-02-06 --sensor sentinel-2 --optical_backend gee --optical_level toa

# 2. Register the downloaded composites in the optical data store (recipe med90)
python -m aria_coseis.optical.store register data/GEE_Optical_Downloads

# 3. Run autoRIFT into a product version (profile g90: 90 m, 360-720 m chips)
python -m aria_coseis.optical.autorift --version exp-mytest --profile g90 --event <event folder>

# Optional: the same per-path offsets with another mosaic, as a new version (no autoRIFT rerun)
python -m aria_coseis.optical.remosaic --source exp-mytest --version exp-mytest-aligned

# Composites of another recipe for events already in the store, on the grid of their med90
# composites (plan only reads; build exports, downloads and registers)
python -m aria_coseis.optical.composites plan --recipe seas90 --testbed
python -m aria_coseis.optical.composites build --recipe seas90 --event <event folder>
python -m aria_coseis.optical.autorift --version exp-seas90 --recipe seas90 --event <event folder>
```
- **Requirements:**
  - an Earth Engine account authenticated with `earthengine authenticate`, with access to the Cloud project `coseis-1`
  - Google Cloud credentials for downloading (e.g. `gcloud auth application-default login`)
  - the export bucket set in `COSEIS_GCS_BUCKET`
- **Event selection:** only strike-slip events are processed for optical.
- **Optical data store** (`aria_coseis.optical.store`, root `COSEIS_OPTICAL_DIR`): composites are kept by recipe and products by version, each version with the code, parameters and composites that made it (`products/<version>/VERSION.json`, `catalog.csv`, `<event>/run_info.json`). `python -m aria_coseis.optical.store info` lists what is there.
- **Composite recipes** (`composites/recipes.json` in the store): `med90` (the ±90-day medians, made by historic mode); `seas90` (PRE is the POST window one year earlier, so season and sun match); `med90snow` and `seas90snow` (the same with snow masked in every scene). The last three are made by `aria_coseis.optical.composites` for events already in the store, with the same AOI, grid and paths as their `med90` composites. `--testbed` is Ridgecrest 2019, Pazarcık 2023, Palu 2018 and Mandalay 2025.
- **Results:** one GeoTIFF per event, `products/<version>/<event>/<event>_<version>_offsets.tif`: dx, dy and `sigma_h_m` in metres (east and north positive, PRE to POST), NaN nodata, provenance in the metadata; per-path offsets in `paths/`.
  - **Mosaic** (`--mosaic`, default `aligned_weighted`): one constant dx and dy offset per path is removed, fitted to the other paths in their overlaps, and the paths are averaged with weights 1 / local variance. `sigma_h_m` is the estimated 1-sigma horizontal uncertainty from the local scatter; it doesn't include errors that all paths share. The offsets removed are in the metadata. `--mosaic mean` gives the plain mean (dx and dy only), as in versions made before.
- **autoRIFT driver:** runs need hyp3-autorift from `cmspeed/hyp3-autorift`, branch `coseis`.
- **Other backends:** `--optical_backend copernicus` or `element84` only search and pair Sentinel-2 scenes (they don't build composites) and write autoRIFT job JSON. Copernicus writes it only with `--job_list`.

### A custom list of events
```bash
python -m aria_coseis --eq_list events.json --pairing coseismic --job_list
```
`events.json` uses the same format as the `earthquake_info_*.json` files that historic runs write:
```json
[{"title": "M 7.1 - 2025 Southern Tibetan Plateau Earthquake",
  "time": "2025-01-07 01:05:16 UTC",
  "epicenter": {"latitude": 28.639, "longitude": 87.361, "depth_km": 10.0,
                "usgs_event_url": "https://earthquake.usgs.gov/earthquakes/eventpage/us6000pi9w"}}]
```
Listed events are processed as given; the significance criteria below are not applied.

## How events and areas are chosen
- **Significant earthquakes (historic mode):** M ≥ 6.0, depth ≤ 40 km, epicenter on land or near the coast (open-ocean events are excluded). Optical processing additionally requires strike-slip faulting (USGS rake within 45° of 0° or 180°).
- **Area of interest:** the USGS finite-fault model when one exists (buffered by 0.15° for optical), otherwise a 1° × 1° box centered on the epicenter. `--aoi FILE` supplies your own GeoJSON instead.
- **SAR pairs:** per track, the nearest acquisitions before and after the event that cover the area (searched from 90 days before to 30 days after).

## Options
| Option | Meaning |
|---|---|
| `--historic` / `--eq_list FILE` / `--forward` / `--precise` | Run mode (choose one; `--precise` is the processing machine's precise-orbit reruns) |
| `--dates START [END]` | Day or date range, `YYYY-MM-DD` (historic) |
| `--pairing {coseismic,sequential,all}` | SAR pair selection; required for SAR |
| `--job_list` | Write HyP3 job JSON |
| `--resolution M` | topsApp output resolution in meters (default 30) |
| `--sensor {sar,sentinel-2,landsat}` | Imagery (default `sar`) |
| `--optical_backend {copernicus,element84,gee}` | Optical data source (default `copernicus`) |
| `--optical_level {toa,sr,raw}` | Optical product level (default `toa`; `raw` is Landsat only) |
| `--aoi FILE` | Custom area of interest (GeoJSON) |

Run `python -m aria_coseis --help` for the full list.

## Where files go
Relative to the repository root; each location can be changed with an environment variable.

| Location | Contents | Override |
|---|---|---|
| `outputs/` | job lists, event summaries, significance tables, AOIs, frame maps | `COSEIS_OUTPUT_DIR` |
| `data/` | Earth Engine downloads, topsApp working folders | `COSEIS_DATA_DIR` |
| `data/COSEIS-ONE_STOP_SHOP/` | product archive (`HISTORIC_EVENTS/`, `URGENT_RESPONSE/`) and its catalogue (`catalog.json`) | `COSEIS_ARCHIVE_DIR` |
| `data/optical/` | optical data store: composites and autoRIFT product versions | `COSEIS_OPTICAL_DIR` |

`outputs/` and `data/` are not tracked by git.

## Forward mode
Forward mode watches USGS for new significant earthquakes. For each one it emails an alert with predicted Sentinel-1 and NISAR overpasses, and processes the SAR pair once post-event data are available. It runs on a schedule (GitHub Actions plus cron jobs on a processing machine) and keeps its state in `active_jobs/`. Operator notes are in [ops/README.md](ops/README.md).

Each SAR product is made twice:
- **Urgent response:** as soon as the post-event SLCs exist, with restituted orbits (precise orbits take about 3 weeks). Named `S1-COSEIS_SAR_UR-...`, in the archive's `URGENT_RESPONSE/`; for every event forward mode processes.
- **Production:** once precise orbits exist, for events that meet the historic significance criteria, with historic mode's pair selection. Named `S1-COSEIS_SAR-...` like the rest of the archive, in `HISTORIC_EVENTS/`.

```
<archive>/URGENT_RESPONSE/2025/m_88_2025_kamchatka_peninsula_russia_earthquake_us6000qw60/
    S1-COSEIS_SAR_UR-A-R-111-tops-20250804_20250723-071639-00155E_00051N-PP-ba44-v1_0_0/
        S1-COSEIS_SAR_UR-A-R-111-tops-20250804_20250723-071639-00155E_00051N-PP-ba44-v1_0_0.nc (and .png)
<archive>/HISTORIC_EVENTS/2025/m_88_2025_kamchatka_peninsula_russia_earthquake_us6000qw60/
    S1-COSEIS_SAR-A-R-111-tops-20250804_20250723-071639-00155E_00051N-PP-ba44-v1_0_0/
        S1-COSEIS_SAR-A-R-111-tops-20250804_20250723-071639-00155E_00051N-PP-ba44-v1_0_0.nc (and .png)
```

## The archive's catalogue
`catalog.json` at the archive root lists every product of the archive: per earthquake, its archive and urgent-response products, SAR and optical, with download links, footprints, the earthquakes each product contains, and each SAR product's job. It is published with the archive. Both cron jobs keep it up to date (`python -m aria_coseis.catalog sync`); `python -m aria_coseis.catalog check` compares it with the files.

Optical products for the archive (`S2-COSEIS_OPT-...`, 30 m east and north displacement and their uncertainty) are made from the optical data store, in the optical environment, and placed beside the event's SAR products: `python -m aria_coseis.optical.netcdf <store event folder>`, then `python -m aria_coseis.catalog sync`.

## Development
```bash
pip install -e ".[test]"
pytest                                             # offline: replays recorded HTTP in tests/cassettes/
ruff check src tests && ruff format --check src tests
```
- Record a cassette for a new test with `pytest --record-mode=new_episodes`.
- After an intended output change, refresh golden files with `UPDATE_GOLDEN=1 pytest` and review the diff.
- Work happens on feature branches with pull requests into `main`; CI runs the tests on every PR. The roadmap and backlog are in [IMPROVEMENT_PLAN.md](IMPROVEMENT_PLAN.md).

Code layout:
```
src/aria_coseis/   config, usgs, significance, aoi, notify, tracking, precise, catalog, sequence,
                   pipeline, modes, cli
                   sar/      search, pairing, coverage, topsapp, products, repack
                   optical/  copernicus, element84, gee, jobs, autorift, netcdf (and the store)
tests/             pytest suite
ops/               forward-mode cron wrappers and operator notes
active_jobs/       forward-mode tracker (written by the scheduled runners)
docs/maps/         overpass maps published on GitHub Pages (written by the runners)
```

## Acknowledgements
The 2026 restructuring of this codebase (the `aria_coseis` package, test suite and CI) was developed with assistance from [Claude Code](https://claude.com/claude-code) (Anthropic); all changes were reviewed by the maintainers.

## Contact
Open an issue in this repository or contact [cole.speed@jpl.nasa.gov](mailto:cole.speed@jpl.nasa.gov).
