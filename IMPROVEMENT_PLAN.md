# COSEIS Improvement Plan

**Goal:** a single `main` that does SAR and optical, is modular and tested, and supports optical in forward mode. Phases 1–2 built this on a separate `develop` branch; Phase 5 cut it over into production on 2026-10-07. Remaining: Phase 3 (optical forward mode), Phase 4 (test gaps), Phase 6 (optical products) and Phase 7 (urgent-response and production SAR products).

## Ground rules (since the cutover, 2026-10-07)
1. **Feature branches into `main`.** Each change gets a branch (named by its GitHub issue number when there is one) and a PR into `main`, merged with a merge commit after CI passes. The `develop` branch is retired.
2. **Merging to `main` deploys.** The GitHub Action runs `main` on its next scheduled run, and the processing machine pulls `main` at the start of every cron cycle (the package is installed editable, so code changes need no reinstall).
   - For changes to forward mode, the tracker or the runners: merge right after a cron cycle, or pause the runners first. Then watch the next cycle (`logs/forward.log`, the Actions tab).
   - A new dependency must be added to `pyproject.toml` and installed on the processing machine (`pip install <pkg>` or conda) before merging.
3. **Commits within a PR are small and single-purpose.** In refactor PRs, a commit that moves code never also changes behavior.
4. **SAR/forward output changes must be deliberate.** Tests check output against real production states (`tests/fixtures/production/`) and golden files. A change that alters them must update them in the same PR, with the reason in the commit message.
5. **Recorded HTTP is a snapshot.** Tests replay USGS/ASF/Copernicus as recorded. Re-recording a cassette (e.g. after USGS revises an event) can change golden files; review those diffs as data updates, not regressions.
6. **Keep the external interface stable.** The CLI flags, the email env vars and the tracker JSON format must keep working. A tracker format change needs a migration of the live files in `active_jobs/`, done in the same PR.

*Before the cutover, `main` was frozen and work went through a `develop` integration branch, with hand-ported hotfixes and "`main` wins" for SAR behavior. Those rules are retired; the phase notes below still refer to them.*

## Status
| Phase | State | Branch / PR |
|---|---|---|
| 1. Reconcile `develop` with `main` | **done** 2026-10-01 | issue #27 → PR #28 |
| 2. Tests, package, layout | **done** (2a–2c 2026-10-05, 2d 2026-10-06) | 2a: #29 → PR #31; 2b: #30 → PR #32; 2c: #33 → PR #34; 2d: #35 → PR #36 |
| 3. Optical forward mode | not started | — |
| 4. Test suite + CI | mostly covered by 2a; gaps remain | — |
| 5. Validation + cutover | **done** 2026-10-07 | branch `cutover` → PR #37; housekeeping → PR |
| 6. Optical products (90 m fixes, then 30 m) | **in progress** | 6a: #43 → PR #44 (data store, done); 6b: #45 → PR #46 (versioned runs); 6c: #51 (path alignment) |
| 7. Urgent-response and production SAR products | **in progress** | issue #56 |

Completed tasks are checked off in place and tagged `DONE <date> (<commit/PR>)`.

## Phase 1: Reconcile `develop` with `main`
Make `develop` a strict superset of `main` (all of `main`'s SAR and forward fixes plus the optical work) before doing anything else. Refactoring two diverged codebases is much harder than refactoring one.

- [x] Merge `main` into `develop`. For `coseis.py`, keep all of `main`'s SAR and forward logic and layer `develop`'s optical additions on top. **DONE 2026-10-01 (c167d73)**
  - `coseis.py` was rebuilt from `main`'s version, not by hand-resolving markers. Every function is byte-identical to `main` or `develop` except seven deliberately merged ones: `add_to_tracker`, `check_significance`, `find_reference_and_secondary_pairs`, `process_earthquake`, `main_forward`, CLI, imports.
  - FFM AOI buffer (0.15°, from `develop` e30e7e9) is applied to **optical only**, so SAR frame selection is unchanged from `main`. *(confirmed 2026-10-01)*
  - `--forward` rejects `--sensor` other than `sar` until Phase 3.
- [x] Adopt `main`'s versions of: the `scripts/active_jobs/` tracker directory, `--process_only`, `run_coseis_forward.sh`, `coseis-cron.yml`, `test-email.yml`, and the 30 m forward default. Remove the stale `scripts/active_job_tracking.json`. **DONE 2026-10-01 (c167d73)**
  - The `--resolution` default is now 30 m for all modes (`develop` had 90). Revisit if optical products can't be generated at 30 m.
- [x] Email tiers: primary and secondary only. Remove TERTIARY (`COSEIS_TERTIARY_RECIPIENTS`) everywhere. *(decided 2026-10-01)* **DONE 2026-10-01 (c167d73)**
- [x] Significance criteria *(decided 2026-10-01)*. **DONE 2026-10-01 (c167d73)**
  - historic: M≥6.0, depth ≤40 km, ≤0.5° from coast. The USGS alert-level requirement was removed *(decided 2026-10-01; 7af333d)*
  - forward: keep the M5.5 rule for now, i.e. (M≥5.5 and ≤15 km) or (M≥6.0 and ≤40 km)
  - optical (historic): additionally requires a strike-slip rake (within 45° of 0°/180°). The rake is fetched for optical only, so SAR makes no extra USGS requests (with a 30 s request timeout).
- [x] **Lazy-import optical dependencies** (`ee`, `pystac_client`, `google.cloud.storage`, `osgeo.gdal`). Verified `import coseis` works in the SAR-only `coseis-sar` env. **DONE 2026-10-01 (d4bd3a7)**
- [x] `batch_autorift.py`: hardcoded test path replaced by `--data_dir` (default `scripts/data`, where `coseis.py` writes when run from `scripts/`). **DONE 2026-10-01 (adbb0a5)**
- [x] `environment.yml`: added `earthengine-api`, `google-cloud-storage`, `pystac-client`, `gdal`, and `next_pass` (pip). **DONE 2026-10-01 (63112c0)**
  - `hyp3_autorift` is still undocumented. Decide whether `batch_autorift.py` gets its own environment.
- [x] Equivalence check: historic SAR `--job_list` for 2025-01-07 (Tibet, M7.1) on `main` vs this branch. Job list, AOI, significance CSV/GeoJSON and earthquake info are identical; the only difference is the new `event_id` field on each job (kept for SAR and optical, decided 2026-10-01). Re-verified after the rake change. **DONE 2026-10-01**
- [x] Forward-mode equivalence: the Phase 2a forward and historic SAR tests pass against `main`'s `coseis.py` (apart from `event_id` and the AOI file name). **DONE 2026-10-05 (Phase 2a)**
  - Expected difference: `_partial.json` jobs now include `event_id`.
- [x] Open the Phase 1 issue (#27), rename the branch to `27`, and push. **DONE 2026-10-01**
- [x] Open the PR from `27` into `develop`. **DONE 2026-10-01 (PR #28, merge commit 2cbf4ea)**

## Phase 2: Safety net, then modularize `coseis.py`
Two issues, two PRs into `develop`. 2a must merge before 2b starts.

**2a. Characterization tests (no changes to `coseis.py`).** Issue #29 → PR #31. Pin down current behavior so the refactor can be checked against it. This is the minimum needed to refactor safely, not the full test suite (that's Phase 4). **DONE 2026-10-05 (PR #31)**: 41 tests, about 3 s offline.
- [x] `pytest` scaffold; `.github/workflows/tests.yml` runs on `pull_request` and on pushes to `develop`, never on a schedule. It uses Python 3.11/3.12 and the same packages as `coseis-cron.yml`.
- [x] HTTP recorded once and replayed (`pytest-recording` / vcrpy, one cassette per test module in `tests/cassettes/`, ~6 MB). Requests missing from a cassette fail.
  - Record new tests with `pytest --record-mode=new_episodes`.
  - Re-record a module by deleting its cassette.
  - Refresh golden files with `UPDATE_GOLDEN=1 pytest`.
- [x] Fakes at the outer boundaries only: `subprocess.run` (topsApp), `yagmail.SMTP`, the `next_pass` module. Optical deps aren't needed.
- [x] Tests import code only through `tests/coseis_api.py`; 2b updates that adapter, not the tests.
- [x] What's covered:
  - pure helpers
  - `check_significance` (SAR fails the test if any rake request is made)
  - historic SAR job lists and AOIs (Tibet 2025, Ende 2026, and the non-job-list path)
  - historic optical: Sentinel-2/Copernicus for Kahramanmaraş 2023 (rake filter, buffered FFM AOI, pairing)
  - forward mode
  - CLI routing, including the two exact cron command lines
- [x] Forward tests are seeded from and checked against **real production states** (`tests/fixtures/production/`):
  - The Tamarindo discovery reproduces production commit ff08a73's tracker entry and partial jobs.
  - Ende D61 processing reproduces 92edeb3's READY_FOR_EMAIL state.
  - Also covered: no post-event data yet, topsApp failure → FAILED_NEEDS_ATTENTION, the email run removing the event (as in 595ed24), the runners ignoring each other's states, and the lock file.
- [x] One-off check (not committed): `main`'s `coseis.py` passes the same forward and historic SAR tests once `event_id` and the AOI file name are normalized.
- Not covered in 2a (moved to Phase 4): the Element84 backend, the GEE export/download/manifest path, `batch_autorift.py`.

**2b. Refactor into a package.** **DONE 2026-10-05 (issue #30 → PR #32)**: one PR, one commit per moved module, all tests green after every commit. Uses the standard **src layout** with import name `aria_coseis`, independent of any GitHub repo rename (see backlog).
```
<repo root>/
  pyproject.toml            # name = "aria-coseis"
  src/aria_coseis/
    config.py               # URLs, thresholds, paths, lock file, recipients, GitHub Pages base URL
    utils.py                # to_snake_case, convert_time
    usgs.py  significance.py  aoi.py  notify.py
    sar/      search.py  pairing.py  topsapp.py
    optical/  copernicus.py  element84.py  gee.py  jobs.py
    tracking.py  pipeline.py  modes.py  cli.py
  tests/
  scripts/coseis.py         # shim: adds src/ to sys.path, calls aria_coseis.cli.main()
```
- [x] `cd scripts && python coseis.py ...` is unchanged: cron, GitHub Actions, `run_coseis_forward.sh` and the `coseis-sar` env need no edits, and nothing is installed in production. A test runs the shim from `scripts/` as a subprocess; a live historic run through it matches the golden output.
- [x] Moved in this order: skeleton (everything in `legacy.py`) → config → utils → notify → usgs → aoi → significance → sar → optical → tracking → pipeline → modes → delete `legacy.py`.
- [x] Moves are verbatim. A script checked all 49 functions against the original `coseis.py`; the only edit is reading `root_dir`, `TRACKING_DIR` and the recipients as `config.X`.
- [x] `GITHUB_PAGES_BASE_URL` moved to `config.py`.
- [x] `COSEIS_DATA_DIR`, `COSEIS_TRACKING_DIR`, `COSEIS_LOCK_FILE` overrides, with defaults unchanged. This enables the Phase 5 shadow run without sharing production's lock file.

**2c. Cleanup (behavior-neutral).** Kept out of 2b so its diff stays pure relocation. **DONE 2026-10-05 (issue #33)**
- [x] `ruff format` (PEP 8, 99 columns) over `src/`, `tests/` and `scripts/coseis.py`, in a formatting-only commit; the AST of every file is unchanged apart from docstring whitespace.
- [x] `ruff check` (pycodestyle, pyflakes, import sorting) with auto-fixes only, and CI runs `ruff check` and `ruff format --check`.
  - E501 (line length) is ignored: code fits in 99 columns, while long strings, docstrings and HTML templates are left as is.
  - Other scripts (`batch_autorift.py`, the job-list utilities, `s3_upload_aria_share/`) are out of scope.
- [x] Type hints on all top-level functions, one commit per module, with `from __future__ import annotations`. Verified that the code is identical once annotations are removed.
- [x] Stale docstrings, comments and one log message fixed (near-land ~1°, CLI examples, GEE 90-day windows, ASF ±90-day search).
- [x] Dead code removed: `scripts/coseis_sar.py`, `check_for_new_data`, a commented-out debug print. `create_directories_from_json` is kept pending a decision (see backlog).
- [x] `README.md` rewritten for the package layout and current CLI.

**2d. Repository layout.** **DONE 2026-10-06 (issue #35 → PR #36)**: GitHub holds only what historic and forward mode need. Decisions (2026-10-06): partial jobs in `active_jobs/partials/`, untracked outputs in `outputs/`, cron wrapper tracked in `ops/`, archive tag plus a local copy, and no routine `main` → `develop` syncs.
```
.github/workflows/   coseis-cron.yml, tests.yml, test-email.yml
src/aria_coseis/     package; python -m aria_coseis (aria-coseis); optical/autorift.py (was scripts/batch_autorift.py)
tests/
active_jobs/         tracker JSONs; partials/ holds partial HyP3 jobs (bot-committed)
docs/maps/           GitHub Pages overpass maps (bot-committed)
ops/                 run_coseis_forward.sh (processing-machine cron wrapper)
pyproject.toml  environment.yml  README.md  IMPROVEMENT_PLAN.md
```
- [x] Dependencies declared in `pyproject.toml`, with optional `forward` (next_pass), `optical` and `test` groups; `requirements-test.txt` removed; `environment.yml` installs the package.
- [x] All file locations come from `config` relative to the repo root (`TRACKING_DIR`, `PARTIALS_DIR`, `MAPS_DIR`, `OUTPUT_DIR`, `root_dir`), each overridable by `COSEIS_*`. Trackers keep bare partial-job file names, so live entries still work after the move.
- [x] `scripts/batch_autorift.py` moved to `aria_coseis.optical.autorift` (`git mv`; default `--data_dir` is now the data dir) and formatted with ruff.
- [x] Cron wrapper moved to `ops/` and updated: repo root, `python -m aria_coseis`, `logs/forward.log`, `COSEIS_LOCK_FILE`, `git add -A active_jobs/`.
- [x] `coseis-cron.yml` installs `.[forward]`, runs from the root, and stages `active_jobs/` and `docs/maps/`. This takes effect only on `main`, at cutover.
- [x] Untracked, but kept locally and gitignored: `scripts/`, `hyp3/`, `job_lists/`, `s3_upload_aria_share/`, `docs/*.txt`, `requirements.txt`. Recoverable from tag `archive/pre-layout` and a local copy in `../coseis-archive/`.
- [x] Verified from a fresh clone: install, ruff, and all tests pass; a live historic run from the root writes only to `outputs/` and matches the golden job list.
- [x] The processing machine doesn't use `hyp3/`, `job_lists/` or `s3_upload_aria_share/` (confirmed 2026-10-06), so nothing there needs a backup at cutover.

## Phase 3: Optical in forward mode
Open design questions to settle in the issue before writing code:
- **Tracker schema:** per-sensor entries under each event (e.g. `tracks.sar[...]`, `tracks.optical[...]`) with independent states. The existing SAR entries must stay readable.
- **Trigger:** what counts as "post-event data ready"? First cloud-free S2/Landsat scene over the AOI, or N days of composite window? GEE composites need a post-event window, so near-real-time optical will be partial.
- **Filtering:** apply the strike-slip rake filter in forward mode? (Rake is often unavailable in the first hours after an event.)
- **Where it runs:** GEE export plus autoRIFT runs locally (like topsApp) or elsewhere, and what credentials that needs.
- **Notifications:** optical results in the existing "processing complete" email or in a separate one.
- [ ] Implement behind an opt-in flag (e.g. `--sensors sar,optical`) that defaults to SAR only, so cutover behavior is unchanged unless enabled.

## Phase 4: Test suite and CI
Most of the planned Phase 4 tests were written in 2a:
- pure helpers, pairing modes, the rake filter
- the full tracker state machine, including failure → FAILED_NEEDS_ATTENTION
- email recipients and subjects
- CLI routing
- CI on pull requests

Remaining gaps:
- [ ] Element84 backend (needs `pystac-client` in CI).
- [ ] GEE path with `ee`/GCS faked: composite export → download → merge → manifest, plus Landsat mission/band selection.
- [ ] `batch_autorift.py` on a small raster pair.
- [ ] S1C/S1D acquisition-date limits in `get_SLCs` (a small synthetic ASF response).
- [ ] Email body rendering (beyond the subject/recipient checks that exist).
- [ ] An opt-in integration test (marked, skipped in CI) that hits live USGS/ASF for one event.
- Lint (`ruff`) in CI moved to 2c.

## Phase 5: Validation and cutover to `main`
**Decision (2026-10-06): cut over directly, without a week-long shadow run.** Forward discovery and processing are already checked against real production runs (Phase 2a), and they also passed against `main`'s own code. A smoke test on the processing machine covers its environment instead, and a brief cron hiccup is acceptable. The significance criteria are deliberately left as they are, to be revisited later together with the manuscript.

- [x] Health check: no job running, no lock file; the next Tamarindo acquisition (2026-10-08) is after the cutover. **DONE 2026-10-07**
- [x] Smoke test on the processing machine: temporary clone of `develop` run with `PYTHONPATH=src` and the `COSEIS_*` overrides on a scratch copy of the live tracker, `--forward --process_only --do_processing`. Ran cleanly: no post-event data, tracker unchanged. **DONE 2026-10-07**
- [x] Paused the local cron and disabled the `coseis-cron.yml` workflow. **DONE 2026-10-07**
- [x] Tagged `main` as `pre-cutover` (595ed24). **DONE 2026-10-07**
- [x] Cutover branch from `main`:
  - `develop` merged with an explicit merge commit, so the cutover can be reverted as a single commit
  - the merge removes `scripts/`, so the live tracker (`us6000tymj.json`) and its two partial jobs were restored from `pre-cutover`, byte-identical, and moved into `active_jobs/` and `active_jobs/partials/`
  - verified that each tracker entry's partial file resolves, and that a `--process_only` run through the new code on a copy leaves the tracker unchanged

  **DONE 2026-10-07**
- [x] Cutover PR into `main`: CI green, merged with a merge commit. **DONE 2026-10-07 (PR #37, 3b9a0c5)**
  - A temporary GitHub server error blocked creating branches for about 30 minutes; nothing was affected.
- [x] Processing machine: **DONE 2026-10-07**
  - `origin` set to `cmspeed/coseis-sar`; `git pull` on `main`
  - `pip install -e . --no-deps` in `coseis-sar` (`--no-deps` so pip doesn't replace conda-installed packages)
  - check `python -m aria_coseis --help`
  - crontab: `COSEIS_DATA_DIR=<repo>/scripts/data <repo>/ops/run_coseis_forward.sh`, keeping the existing topsApp products in place
  - run the wrapper once by hand; check `logs/forward.log` and `git log`. The first attempt failed on stale smoke-test `COSEIS_*` exports in that shell; it was clean after unsetting them.
- [x] Re-enabled the `coseis-cron.yml` workflow and triggered it once by hand: install of `.[forward]`, discovery, no changes to commit. **DONE 2026-10-07**
- [x] First real processing on the new code: Tamarindo D157 (2026-09-26 → 2026-10-08) ran cleanly; the tracker push failed under cron (HTTPS remote, see backlog) until pushed by hand. A165 is still waiting for data. **DONE 2026-10-08**
- Rollback (not needed so far): revert the cutover merge commit 3b9a0c5 on `main` (this also reverses the tracker moves) and point the crontab back at `scripts/run_coseis_forward.sh`. The `pre-cutover` tag marks the old state.
- [x] Branch model after cutover: feature branches with PRs into `main`; `develop` retired and deleted. Ground rules, README (with a new `ops/README.md`), CI trigger and the wrapper's conda setup updated in the housekeeping PR. **DONE 2026-10-07**
- Deferred: historic SAR and optical comparisons against existing products (covered for SAR by the golden tests; optical with Phase 4).

## Phase 6: Optical products (90 m fixes, then 30 m)
**Goal:** one reproducible set of optical offset mosaics for every event, with no doubt about how each one was made. The deliverable is a GeoTIFF per event: dx and dy in metres, a quality measure in band 3, and metadata. Decisions (2026-10-14): fix and test at 90 m before any 30 m run; the testbed is Ridgecrest 2019 (control: desert, little sun change), Pazarcık 2023 (snow, winter to spring) and Palu 2018 (tropical forest, sun crossing the zenith); composites and product versions are kept apart in one data store outside the git clones.

**6a. Data store and provenance.** **DONE 2026-10-14 (issue #43 → PR #44)**
- [x] `aria_coseis.optical.store`: composites by recipe (`composites/<event>/`, read-only, one record each with checksum and source), product versions (`products/<version>/` with `VERSION.json` and `catalog.csv`), intermediates (`work/`), and USGS metadata for every event (`events.json`). Root: `COSEIS_OPTICAL_DIR` (production: a folder outside the git clones).
- [x] Register the first products as version `v0` (hard links; `data/GEE_Optical_Downloads` is frozen) with the code that made each event.
- [x] hyp3-autorift: the uncommitted driver edits behind every v0 product are committed on the fork (`cmspeed/hyp3-autorift`, branch `coseis`, tag `coseis-v0`); later driver fixes follow on that branch. **DONE 2026-10-14**

**6b. Processing profiles and versioned runs** (from the 30 m work). Issue #45. **DONE 2026-10-15**: checked on Ridgecrest. `legacy90` reproduces v0 on the same grid (99.4–99.8 % of nodes bit-identical; the rest is the Wallis fill's random noise), and `g90` matches v0's statistics on its aligned grid (no glaciers there).
- [x] Processing profiles (`aria_coseis.optical.autorift_profiles`): `legacy90` reproduces v0; `g90` is v0 without reference velocities or ITS_LIVE parameter tiles; `s2_30m` for later.
- [x] `python -m aria_coseis.optical.autorift --version V`: reads composites from the store and writes `products/V/<event>/` (deliverable, per-path offsets, `run_info.json`) and the catalog. The first run records the profile, recipe, driver options and code commits in `VERSION.json`; later runs must match it, and only `exp-*` versions may use uncommitted code. Failed events are recorded and the batch goes on.
- [x] The deliverable mosaic: dx and dy (mean of the paths), NaN nodata, band names, provenance in the metadata. The quality band follows from 6c.
- [x] `python -m aria_coseis.optical.store register` for new GEE downloads; the old manifest-based batch mode is removed, and the pipeline refuses to download into the frozen v0 folder.

**6c. 90 m testbed, one change at a time** (baseline: v0).
- [ ] No reference velocities and flat Geogrid inputs (also checked on a glacier event).
- [ ] Pre-filter choice and repeatable runs.
- [ ] Composites that match season and sun (a season-matched PRE window, snow masking). Testbed: Ridgecrest, Pazarcık, Palu and Mandalay (added 2026-10-15: several paths, vegetation).
  - [x] Recipes `seas90` (PRE = the POST window 365 d earlier; POST = the med90 POST file), `med90snow` (med90 windows, snow masked per scene: NDSI ≥ 0.4, B8 > 1100, B3 > 1000) and `seas90snow` (both). `python -m aria_coseis.optical.composites plan|build` makes them for store events on the grid of their med90 composites (the AOI is recomputed and must reproduce that grid), for the same paths, and registers them with their scene lists. **Code ready 2026-10-15**; `plan` checked on the four events.
  - [ ] Export and register them for the testbed; g90 runs per recipe; compare. First result (Ridgecrest, 22 GNSS stations): `seas90` removes the northward dy bias of med90 (+0.69 → −0.01 m) but adds an eastward dx bias (−0.10 → +0.34 m).
  - [x] Two more recipes (2026-10-15): `med30` (the 30 days on either side, same year: no season change, more cloud gaps) and `seas90ctrl`, a no-earthquake control (the seas90 PRE window two years before against the seas90 PRE one year before), whose offsets are pure error.
  - [ ] Score every version the same way (`outputs/eval_52/evaluate.py`: GNSS residuals with each recipe's own windows, far-field bias and spread, differences between recipes, controls, seams). Then decide on the recipe, possibly chosen per event by cloudiness: short windows where clouds allow, longer or seasonal ones where they don't. Move the evaluation into the package once it settles.
- [x] **Path seams** (issue #51). Whole paths are offset from each other by 0.1–0.5 m, so the mean of the paths steps at every swath edge. The `aligned_weighted` mosaic removes a constant dx and dy offset per path, fitted by least squares to the median differences on clean overlap nodes, and weights the paths by 1 / local variance (7 × 7 nodes). Band 3 is `sigma_h_m`, the estimated 1-sigma horizontal uncertainty. `python -m aria_coseis.optical.remosaic` applies it to an existing version's per-path files as a new version, without rerunning autoRIFT. **DONE 2026-10-15**: Ridgecrest `exp-g90` → `exp-g90-aligned` (P70 offsets −0.47 m dx, −0.23 m dy). The dx step at the P70 edge goes from −0.27 to 0.01 m; dy steps barely change (0.27 → 0.25 m), since they come from spatially variable sun and snow biases, not from a constant offset. The Sierra Nevada edge of P27 keeps metre-scale differences from snow, for the composites item.
- [x] **Combined product and far-field reference** (2026-10-18). `remosaic --source A --source B` makes every (recipe, path) product a member of one aligned, weighted mosaic. `--far_field_km` subtracts the median beyond that distance from all catalogued ruptures (`aria_coseis.optical.farfield`; the ruptures are saved with the product). On the testbed, `med30snow` + `seas90snow` combined is the best version at 3 of 4 events, with GNSS RMS 0.20 / 0.17 m (Ridgecrest) and 0.21 / 0.44 m (Pazarcık) against 0.46 / 1.02 and 0.27 / 1.05 m for `med90`, and with better coverage. Rationale: `docs/optical_recipe_decision.md` (untracked, with the synopsis).
- [x] **Nine more events and total-error weights** (2026-10-20). On 9 more events (Maduo, Menyuan, Taiwan, Wushi, Nippes, Alabja, Venezuela, Petrinja, Monte Cristo) the `med30snow` + `seas90snow` pair is not robust: `med30snow` is noisy where its 30-day composites are (Taiwan, Alabja, Maduo, Monte Cristo). Mosaic method `aligned_total` weights each member by 1 / (local variance + s²), s being its recipe's structured error: the spread of 10 km block medians beyond the far-field distance on the product itself. Band 3 becomes 1/√Σw. All three snow-masked recipes (`med30snow`, `seas90snow`, `med90snow`) with these weights come within 0.05 m (dy NMAD vs the elastic model) of the best tested option at all 10 events with a fault model, and the uncertainty is calibrated within a factor of ~1.5 against GNSS (0.79–1.47, against 1.36–3.57 with local scatter only). Decision doc §4.9.
- [x] Decide band 3: σ_total from the total-error weights (above).
- [x] **Band 3 calibrated for correlated members and for 30 m** (2026-10-22). At single pixels band 3 of `aligned_total` is too small: RMS |error|/σ_h is 1.08–1.57 at 90 m and 1.26–1.74 at 30 m on the four testbed events (elastic model and GNSS agree). Two causes:
  - The recipes' errors are correlated, mainly `med30snow` with `med90snow`, whose windows overlap.
  - At 30 m the 7 × 7-node window is 210 m, too small to see the pixel noise.
  
  Mosaic method `aligned_correlated` keeps the weights of `aligned_total`, so the 90 m values are unchanged. It makes two changes:
  - It measures local scatter over a 630 m square at any grid spacing.
  - It propagates the members' correlations, measured on the far-field nodes, into band 3.
  
  Offline this gave 0.94–1.25 at 90 m and 0.92–1.16 at 30 m. Decision doc §4.11.
- [x] **Band 3 counts the error at every scale** (2026-10-23). 18–47 % of the error variance lies between the 630 m local window and the 10 km blocks of s, and neither term counts it. So band 3 of `aligned_correlated` is still too small at 90 m: RMS |error|/σ_h has a median of 1.28 over the 11 events with a fault model, and 1.10 against GNSS.
  
  Mosaic method `aligned_scales` measures s on blocks the size of the local window. Local scatter (within a window) and s (between windows) then cover every scale.
  
  Offline it gave 1.05 at 90 m (64 % of points within σ_h, against 63 % for Gaussian errors; 0.83 against GNSS) and 0.91–1.03 at 30 m. It replaces the 15 vs 21 px window question. A new method, so existing versions keep their definitions.
  
  The products `exp-g90-enscl-…` (13 events) and `exp-30m-enscl-…` (4) confirm it:
  - against the model, 1.05 (0.88–1.73) at 90 m and 0.98 (0.91–1.02) at 30 m;
  - against GNSS, 0.70–1.16 at 90 m.
  
  The model RMS error changes by −0.18 m (Nippes, which now gets an s) to +0.11 m (Taiwan). Decision doc §4.13.
- [x] Reprocessed-only composites (one processing version per composite). The full Collection-1 is in the Copernicus Data Space; in Earth Engine it is complete only for 28 of the store's 144 events (mostly 2024–2026). Every window of the three recipes is complete in the Data Space for the other 114 (2015–2023), but not in Earth Engine: at Palu, Taiwan, Petrinja, Nippes and Maduo some windows have no reprocessed scene. A rebuild would read the scenes from the Data Space instead of Earth Engine. Three events have edge paths missing from the Data Space query; check them first. Decision doc §4.13.
  - **Data Space composites** (2026-10-27 to 11-12). `python -m aria_coseis.optical.cdse build` makes the three recipes from Collection-1 Level-1C scenes (B03, B08, B11 downloaded per file) with the Level-2A scene classification as the cloud mask (`*cdse` recipes). At Taiwan they were worse than Earth Engine: some Collection-1 datastrips failed ESA's geometric refinement (`Image_Refining` = `NOT_REFINED`, 3–12 m off), and a later reprocessing of the same tile and date can be the unrefined one. The `*cdseref` recipes keep only refined products (the flag is read from each datastrip's metadata). Combined product, NMAD dx/dy against the elastic model, Earth Engine → `*cdseref`: Taiwan 0.26/0.62 → 0.25/0.47 m, Alabja 0.46/1.36 → 0.38/0.67, Pazarcık 0.45/0.62 → 0.42/0.58, Ridgecrest and Mandalay unchanged. The `*cdseprob` recipes (Level-2A cloud probability as an extra mask) fixed a low-sun shadow bias in the composites but not the offsets; not adopted.
- [ ] Far-field fallback for AOIs with too few nodes beyond the distance (Palu at 50 km), or with an unrepresentative far field: at Nippes 2,550 nodes beyond 25 km set a +5.1 m dy constant, and the product's level is 2.2 m off the elastic model. Options: a minimum share of the scene, the farthest 10 % of nodes, or a flag instead of a correction.
- [x] Record lock: `store.update_catalog` and `add_composite` rewrite their JSON/CSV without a lock, so parallel builds or runs can lose entries. **DONE 2026-11-20**: the store's shared files are updated under a file lock, kept in `COSEIS_OPTICAL_LOCK_DIR` when set (a local folder, for stores on NFS without working locks).
- [ ] Chips under 360 m at 90 m-class postings (synopsis §10 #25). The 360 m floor is a hyp3-autorift driver rule, not an autoRIFT limit; the JPL Ridgecrest test (Feb 2025) preferred 160–320 m chips at 90 m. Compare an 80 m posting with 160–320 m chips (r = 2) and 90 m with r = 1 against 360 m, with the 30 m tests.

**6d. Production runs.**
- [ ] **v1 run** (started 2026-11-20): 143 events (the store's 144 minus Amberley M6.5), largest magnitude first, from two composite sources side by side in separate stores, Data Space (`*cdseref`) and Earth Engine, to compare them across the whole archive. Per source and event: the three recipes, autoRIFT at 30 m (`s2_30m`) and 90 m (`g90`), and the `aligned_scales` combination with and without the far-field correction (`v1-<res>-combined`, `v1-<res>-combined-ff25`). Events before mid-2016 have no seasonal PRE: their combination has two members and says so in its version name. Events before Sentinel-2 (8) and Yujing 2016 (no scenes) are not included.
- [x] Score both sources per event; choose; write the 30 m netCDF products (`S2-COSEIS_OPT-…`) next to the SAR products. **DONE 2026-12-16 (issue #61)**: 16 events delivered (Data Space, 30 m, far-field shift subtracted), true east and north layers plus the 1-sigma horizontal uncertainty; `python -m aria_coseis.optical.netcdf` makes them from the store.

## Phase 7: Urgent-response and production SAR products
**Goal:** the production archive (`HISTORIC_EVENTS/`) holds only products made with precise orbits. Forward processing runs as soon as the post-event SLCs exist, when only restituted orbits are available (precise orbits take about 3 weeks), so its products become urgent-response products, and a second cron job remakes each one with precise orbits. Decisions (2026-11-18):
- Urgent products are named `S1-COSEIS_SAR_UR-...` and go to `URGENT_RESPONSE/<year>/<title>_<event id>/`: the record of what forward mode delivered (its pair and frames), for every forward-processed event. The record starts with events after 2026-07-31, the end of the historic archive.
- Production products keep the usual name and go to `HISTORIC_EVENTS/`: only events that meet the historic significance criteria, with historic mode's pair selection (re-selected by the precise runner, not the urgent job), so `HISTORIC_EVENTS/` stays what a historic run makes.
- Shared pairs follow the archive's rules: one urgent copy per product, in the largest event's folder; a production product belongs to the largest significant event its pair contains and is made once.
- Both cron jobs write to the one-stop-shop archive (`COSEIS-ONE_STOP_SHOP_COMPRESSED`, to be renamed without `_COMPRESSED` when the uncompressed copies are removed: then only `COSEIS_ARCHIVE_DIR` in the crontab changes). topsApp's working folders stay on the processing machine's local disk.
- Products are stored compressed only. DockerizedTopsApp `dev` now compresses its extra layers itself; placement still repacks any layer left uncompressed, as a safety net.
- The processing machine cannot email: its notifications go through `active_jobs/outbox/`, which the existing Action emails.

**7a. Two cron jobs.**
- [x] Urgent runner places its product in `URGENT_RESPONSE/` under the urgent name, compressed with the archive's repack code (`sar/repack.py`, checked against topsApp's file before it is renamed into place; never overwrites), and queues it (`MANIFESTS/precise_queue/`). A run that writes no product is now reported as failed.
- [x] `python -m aria_coseis --precise` (`ops/run_coseis_precise.sh`, every 6 h): finds the owner (largest event that meets the historic criteria, current USGS values), selects historic mode's pair for it on the track, waits until ASF serves precise orbits for every SLC of that pair, runs it on its own cores (17-33) and lock, checks the orbits, and places it in `HISTORIC_EVENTS/`. Flags entries still without a pair or precise orbits after 30 days.
- [x] Shared pairs: a forward job with exactly the SLCs of an existing urgent product is not run again (the event is linked to it; forward mode used to run the same job once per event of a sequence, e.g. Ende A112 six times); an urgent product sits in the largest event's folder; a production pair is run once; queue entries are rewritten under a local lock by both runners.
- [x] Ownership is judged on the historic pair, not on the urgent product's window: the owner is the largest eligible event that used the urgent product, and it moves to a larger queued event only if the selected pair contains it (an urgent window can contain a larger event that the smaller event's own pair does not, e.g. Vanuatu M6.1 and M6.0 on A154).
- [x] Notifications: outbox committed by the precise wrapper, emailed by the Action; a shared `flock` around every git step of both cron wrappers; one Action run at a time.
- [x] Validated end to end in a sandbox (2026-11-18): real topsApp rerun of Noda A141 with historic mode's pair (20260627_20260709), precise orbits on both dates, compressed placement, queue entry done, notification pushed to a local origin under the git lock.
- [ ] Deploy: crontab entries with `COSEIS_ARCHIVE_DIR`, pause the runners for the merge; then set the 5 waiting backfill entries (Nagqu A143/A070/D077, Vanuatu A154 twice) to `pending` so the runner makes them.

**7b. Follow-ups.**
- [x] Backfill (2026-11-18/19): 54 urgent products for the events forward mode processed since 2026-08-01 (queue status `backfill`); 14 production products of the 12 historic-significant events after 2026-07-31, run locally and placed in `HISTORIC_EVENTS/`. 5 jobs wait for precise orbits (Nagqu A143/A070/D077, Vanuatu A154 twice): left to the precise runner after deployment.
- [x] The 4 HISTORIC products with a restituted orbit (Asadabad A071 and D078, Noda A141, Puerto Madero D099; the other 1,103 are precise on both dates): rerun with precise orbits and historic mode's pair (2026-11-19). Asadabad and Puerto Madero kept their scenes and names; Noda A141 moved to 20260627_20260709. The restituted files are not kept (deleted with the archive cleanup).
- [x] **Azimuth offsets + along the flight direction.** topsApp writes `azimuthPixelOffsets` as + against the flight direction (both orbits; checked across the Ridgecrest and Myanmar faults). The archive convention is + along flight: placement negates the layer (fill, NaN and zeros kept) and replaces its description, checked value by value before the rename; products already carrying the new description are placed unchanged. Temporary until the flip is built into DockerizedTopsApp's `coseis_sar` process. **DONE 2026-12-14 (issue #59)**
- [ ] Viewer: show production products only for now; later perhaps urgent products with a "restituted orbits" badge, replaced when the production product arrives.
- [x] **Catalogue and aria-share after the backfill** (2026-11-19: 396 entries, 1,121 products; uploaded and checked; viewer data pushed to the open viewer PR). Done by hand: add the 12 events after 2026-07-31 and their production products to the SAR catalogue (the cleaned `earthquake_info_..._2014-10-01_2026-07-31_..._20261031.json`), with related events for the shared pairs; viewer `catalog.json`, metadata, STAC and `layers.json` (per-layer download index); preview PNGs from Grace; an upload list for the user's `aws s3` push and the post-upload check. Decide whether the catalogue and viewer also list `URGENT_RESPONSE/` (viewer: production only for now).
- [x] **Automate the catalogue update.** **DONE 2026-12-16 (issue #61)**: one `catalog.json` at the archive root for archive and urgent products, SAR and optical (`aria_coseis.catalog`, with the sequence rules in `aria_coseis.sequence`); converted once from the 2026 catalogue (archived products dropped) and synced by both cron wrappers after processing; field names follow forward mode's jobs. The 2026 catalogue's review notes on related earthquakes are kept on the `related_events` entries (2026-12-16).
- [x] **Viewer files per new product** from the cron (`aria_coseis.viewer`, run after `catalog sync` by both wrappers; needs the viewer repo's generator, see `ops/README.md`). **DONE 2026-12-21.** Still open: the upload script then uploads these files instead of generating them (kept outside the repo).

## Backlog: longer-term improvements
Proposed along the way and not yet scheduled. Move items into a phase when picked up.

**Operations / reliability**
- [x] The forward lock file is configurable in both Python and `ops/run_coseis_forward.sh` (`COSEIS_LOCK_FILE`). **DONE 2026-10-06 (Phase 2d)**
- [ ] **Pin forward-mode dependencies.** The email workflow installs `.[forward]`, which pulls `next_pass` from git HEAD and unpinned core packages; an upstream change already broke it once (`main` e71d3d0 "Fix next_pass import path"). Pin `next_pass` to a commit or release in `pyproject.toml` and add a constraints file for the workflow.
- [x] **Stale-lock detection.** The lock records its owner's process ID; a lock whose process is gone (or a legacy lock older than 12 h) is removed by both the wrapper and Python. **DONE 2026-10-07**
- [ ] **Alert on `FAILED_NEEDS_ATTENTION`** and on repeated cron failures (e.g. an email to secondary recipients), instead of relying on someone reading `log_tracking.txt`.
- [x] **Push-race retry.** Both runners rebase and retry their push up to three times. The wrapper also pushes commits left from an earlier failed push and aborts cleanly on a real conflict (logged); the Action fails visibly. **DONE 2026-10-07**
- [x] **Cron push authentication.** After the cutover `origin` was an HTTPS URL, which can't authenticate under cron, so every push failed from the first real processing (Tamarindo D157, 2026-10-08) until one was pushed by hand. The remote is back on SSH (deploy key); the wrapper now logs git's output and never waits for a password prompt; `ops/README.md` documents the SSH requirement and a cron-like test. **DONE 2026-10-08**
- [ ] Rotate or trim `logs/forward.log` (formerly `scripts/log_tracking.txt`).
- [x] **Faster forward Action installs.** Installing with pip took about 2.5 of the ~3 minutes of every run (48 runs a day). The workflow now installs with uv (pinned, with a CI-pruned cache keyed on `pyproject.toml`). In a local test: 196 s with an empty cache (the first run), 6–13 s afterwards. **DONE 2026-10-15 (issue #49)**
- [x] **Tracker push blocked by build metadata.** `src/aria_coseis.egg-info/` was tracked (committed in Phase 2b, before `.gitignore` covered it). The Action's `pip install -e` rewrites it whenever files are added to the package (here #44), which left an unstaged change; the first run that had tracker changes to save then failed at `git pull --rebase`, so the state was never pushed and every following run repeated the same emails (2026-10-15, from 01:58 UTC). The folder is untracked now, and the workflow pulls with `--autostash`. **DONE 2026-10-15**
- [x] Fix the misleading cron comment: `*/50` runs at :00 and :50, not every 50 minutes. **DONE 2026-10-06 (Phase 2d)**

**Code quality**
- [ ] **Cut the test suite to a few end-to-end checks** (decided 2026-12-16; its own PR). 166 cases now, more than half for optical code that is to be pruned. Keep 6: forward discovery (`test_discovery_matches_production`), forward processing (`test_processing_success_matches_production`), the results email (`test_email_run_reports_and_removes_finished_event`), the precise rerun (`test_production_product`), no machine paths in git (`test_git_files_hold_no_machine_paths`) and the historic SAR job list (`test_hyp3_job_list`). Remove the other test files and the cassettes and golden files only they use.
- [ ] **Tracker failure messages hold the topsApp environment's name**, which can name the machine (seen in an Ossora tracker, 2026-12): pass them through `notify.portable` and mask `COSEIS_TOPSAPP_ENV` there.
- [ ] **Untracked source files don't make a run "dirty".** `store.git_state` ignores untracked files, so a run that imports a new module that isn't committed yet is recorded as clean code. Count untracked files inside the package as dirty (and hash them), or refuse to run with them.
- [ ] `test_lock_file_blocks_a_second_run` hardcodes the default lock path and fails when `COSEIS_LOCK_FILE` is set (it passes in CI). Read the path from `config`.
- [ ] `--eq_list` runs skip `check_significance`, so custom event lists are processed as given. Decide whether lists should be filtered too.
- [ ] Single-date historic queries build `starttime` as `YYYY-MM-DD00:00:00` (no separator). USGS accepts it, but it's malformed; use `YYYY-MM-DDT00:00:00`.
- [ ] `optical/element84.py` has a bare `except:` (marked `noqa: E722`), which also swallows `KeyboardInterrupt`/`SystemExit`. Narrow it to `except Exception:` with a test.
- [ ] **Near-land filter buffers twice.** `get_coastline` buffers the land polygons by 0.5°, then `withinCoastline` buffers that again by 0.5° for every earthquake. So the effective distance is about 1°, not the documented 0.5°, and the repeated buffer is slow. Decide on the intended distance, buffer once, and update the significance tests.
- [ ] Forward discovery fetches the same ASF frame search twice per event (`main_forward`, then `add_to_tracker`). Pass the result through.
- [ ] Historic mode without `--job_list` only writes pair JSON and frame maps; `create_directories_from_json` is never called (dead code), and topsApp runs only in forward mode. Remove it, or wire up local historic processing if that's wanted.
- [x] Untrack `scripts/__pycache__/` (a tracked `.pyc` made every local import dirty the tree). **DONE 2026-10-05 (Phase 2a branch)**
- [ ] Replace `print` with `logging` (levels, timestamps), especially for cron logs.
- [ ] Move tunables (magnitude/depth thresholds, coastline buffer, date windows, rake tolerance) into `aria_coseis.config` (endpoints, paths, recipients and the cloud threshold are there since 2b). Today they're scattered literals, and docstrings already disagree with the code.
- [ ] CLI cleanup: the forward branch repeats `--job_list`, `--dates` and `--aoi` checks twice, and `--pairing` is required for forward even though only `coseismic` is used.
- [ ] SAR historic AOI output is named `<title>_sar_toa_AOI.geojson` (an optical level in a SAR filename). Name it by sensor only.
- [x] Console entry point: `aria-coseis` and `python -m aria_coseis`. **DONE 2026-10-06 (Phase 2d)**

**Repo**
- [ ] Rename the GitHub repo to `aria-coseis` (from `cmspeed/coseis-sar`).
  - Pages URLs **don't redirect**, so the same day: hotfix `GITHUB_PAGES_BASE_URL` on `main` (it's in `config.py` after 2b), merge `main` into `develop`, and update `origin` on both machines.
  - Links in already-sent emails break unless a stub `coseis-sar` Pages site redirects.
  - Keep the `coseis-sar` mamba env name and the processing machine's clone folder, which cron and `run_coseis_forward.sh` reference.
- [x] Stale `.gitignore` entry for the tracked cron wrapper removed; the wrapper now lives in `ops/`. **DONE 2026-10-06 (Phase 2d)**

**Science / products**
- [ ] Record per-product provenance (`coseis.py` commit SHA, parameters, scene IDs) in the outputs and HyP3 job metadata.
- [ ] Bring `s3_upload_aria_share/` into the pipeline (or document it) so finished products are uploaded automatically.
- [x] **autoRIFT across projections.** The ITS_LIVE parameter tile is chosen by the scene center and has its own projection (that UTM zone, or polar stereographic EPSG:3413 north of about 60°N), while composites are in the epicenter's UTM zone. When they differed, the DEM was cropped with coordinates from the wrong projection and Geogrid aborted with a negative grid size (Mandalay 2025, straddling 96°E; Hubbard Glacier, Kaktovik, Chukotskiy and two Mosquito Lake events on the polar tile). The tile rasters are now reprojected to the image's projection; events whose tile matches are unaffected (identical DEM crop and Geogrid output). **DONE 2026-10-14 (issue #41 → PR #42)**
- [ ] autoRIFT batch: per-event error handling (a failed event is left at `PROCESSING_AUTORIFT` and must be reset by hand), relative manifest paths, and parallel events.
- [x] **Scene selection coverage filter.** Historic pairing and forward tracking kept a date only if its frames covered >95% of the track's *largest* single-date footprint over the AOI. One date with an extra frame then disqualified every regular pass, and small frame-edge shifts lengthened windows: the 2014-10-01 to 2026-07-31 historic run left 80 event-tracks without a coseismic pair. One shared check now (`sar/coverage.py`): a date is usable at ≥80% of the track's median footprint; if no date on one side of the event reaches that (coverage changed at the event), that side is measured against its own median. Validated with a full historic run against the archive: 1,074 of the 1,107 HISTORIC products reproduced exactly (1,034 before), 7 more on the same dates, none without a pair on its track. The remaining differences (hand-chosen pairs, other valid pairs of the Sep 2025 processing, edge tracks not processed by decision) are listed with reasons in the validation run's reconciliation table (kept outside the repository), the baseline for future comparisons. **DONE 2026-11-11 (issue #54)**
- [ ] **Edge tracks.** The code pairs any track that touches the AOI, including ones covering a few percent of it (forward mode produces them; 15 such historic tracks were not backfilled, and the archive already holds 182 products under 20%). Decide whether to add a minimum AOI coverage.
- [ ] **Forward post-event coverage reference.** Forward tracking measures post-event dates only against the post-event dates found so far, so the first pass after an event is always accepted, even if it is partial. Use the track's pre-event typical footprint instead (needs a tracker field and a migration of `active_jobs/`).
