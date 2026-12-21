"""Settings: API endpoints, thresholds, working paths and email recipients."""

from __future__ import annotations

import logging
import os

# Set logging level to WARNING to suppress DEBUG and INFO logs
logging.basicConfig(level=logging.WARNING)

# API endpoints
USGS_api_hourly = "https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/all_hour.geojson"  # USGS Earthquake API - Hourly
USGS_api_daily = "https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/all_day.geojson"  # USGS Earthquake API - Daily
USGS_api_30day = "https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/all_month.geojson"  # USGS Earthquake API - Monthly
USGS_api_alltime = (
    "https://earthquake.usgs.gov/fdsnws/event/1/query"  # USGS Earthquake API - All Time
)
coastline_api = "https://raw.githubusercontent.com/OSGeo/PROJ/refs/heads/master/docs/plot/data/coastline.geojson"  # Coastline API
ASF_DAAC_API = "https://api.daac.asf.alaska.edu/services/search/param"  # ASF DAAC API endpoint
CMR_API_URL = "https://cmr.earthdata.nasa.gov/search/granules.json"  # NASA CMR API endpoint

# Published overpass maps (docs/maps/ on GitHub Pages). Pages URLs do not redirect if the repo is renamed.
GITHUB_PAGES_BASE_URL = "https://cmspeed.github.io/coseis-sar"
# Processing outputs. Override with COSEIS_DATA_DIR (e.g. for a shadow run on the processing machine).
root_dir = os.environ.get("COSEIS_DATA_DIR") or os.path.join(os.getcwd(), "data")

# Global variables
OPTICAL_CLOUD_THRESHOLD = 20.0  # Maximum cloud cover percentage for optical data

# Paths below are relative to the working directory unless absolute; cron and GitHub Actions
# run from the repository root.

# Forward-mode tracker (one JSON per event) and partial HyP3 job files awaiting post-event data
TRACKING_DIR = os.environ.get("COSEIS_TRACKING_DIR") or "active_jobs"
PARTIALS_DIR = os.environ.get("COSEIS_PARTIALS_DIR") or os.path.join(TRACKING_DIR, "partials")

# Overpass maps published on GitHub Pages (served from docs/ on main)
MAPS_DIR = os.environ.get("COSEIS_MAPS_DIR") or os.path.join("docs", "maps")

# Untracked run outputs: AOIs, frame maps, job lists, significance tables, next-pass results
OUTPUT_DIR = os.environ.get("COSEIS_OUTPUT_DIR") or "outputs"

# Optical composites and autoRIFT products, by recipe and product version (aria_coseis.optical.store).
# In production it lives outside the git clones (set COSEIS_OPTICAL_DIR).
OPTICAL_DIR = os.environ.get("COSEIS_OPTICAL_DIR") or os.path.join("data", "optical")

# Prevents overlapping forward runs; run_coseis_forward.sh checks the default path too
LOCK_FILE = os.environ.get("COSEIS_LOCK_FILE") or "/tmp/coseis_processing.lock"

# SAR product archive (the one-stop shop). Forward mode places urgent-response products
# (restituted orbits) in URGENT_RESPONSE/ and, once precise orbits exist, production products in
# HISTORIC_EVENTS/. The processing machine sets COSEIS_ARCHIVE_DIR in its crontab.
ARCHIVE_DIR = os.environ.get("COSEIS_ARCHIVE_DIR") or os.path.join("data", "COSEIS-ONE_STOP_SHOP")

# Where the archive is published (a copy of ARCHIVE_DIR); the catalogue's download links point here
ARCHIVE_URL = (
    os.environ.get("COSEIS_ARCHIVE_URL") or "https://aria-share.jpl.nasa.gov/COSEIS-ONE_STOP_SHOP/"
)

# Files in git (trackers, the outbox) never hold machine paths: locations in the archive and in the
# data folder are written as <archive>/... and <data>/... (notify.portable). Emails put the real
# roots back (notify.displayed) from these variables, which the Action reads from repository
# secrets; unset, the tags stay.
ARCHIVE_DISPLAY_ROOT = os.environ.get("COSEIS_ARCHIVE_DISPLAY_ROOT") or ""
DATA_DISPLAY_ROOT = os.environ.get("COSEIS_DATA_DISPLAY_ROOT") or ""

# Precise-orbit reruns (aria_coseis.precise): their own lock, so they never hold up urgent
# processing, and their own cores
PRECISE_LOCK_FILE = os.environ.get("COSEIS_PRECISE_LOCK_FILE") or "/tmp/coseis_precise.lock"
# A queued product is flagged for attention if precise orbits (or a historic-mode pair) are still
# missing after this long
PRECISE_GIVE_UP_DAYS = 30
# Held (on local disk) while either runner reads and rewrites a queue entry
QUEUE_LOCK_FILE = os.environ.get("COSEIS_QUEUE_LOCK_FILE") or "/tmp/coseis_precise_queue.lock"
# Held (on local disk) while either runner syncs the archive's catalogue (aria_coseis.catalog)
CATALOG_LOCK_FILE = os.environ.get("COSEIS_CATALOG_LOCK_FILE") or "/tmp/coseis_catalog.lock"

# Viewer files (images, metadata.json, layers.json) of each product, made by the viewer repo's
# generator (aria_coseis.viewer). All three must be set, else the step does nothing.
VIEWER_GENERATOR = os.environ.get("COSEIS_VIEWER_GENERATOR") or ""  # the repo's generator/ folder
VIEWER_PYTHON = os.environ.get("COSEIS_VIEWER_PYTHON") or ""  # Python of its pixi environment
VIEWER_OUT = os.environ.get("COSEIS_VIEWER_OUT") or ""  # output folder (holds pngs/, pngs_urgent/)
VIEWER_LIMIT = int(os.environ.get("COSEIS_VIEWER_LIMIT") or 20)  # datasets per run (0: no limit)
VIEWER_LOCK_FILE = os.environ.get("COSEIS_VIEWER_LOCK_FILE") or "/tmp/coseis_viewer.lock"

# topsApp: conda environment (the processing machine sets COSEIS_TOPSAPP_ENV in its crontab) and
# the CPU cores each runner pins it to (taskset -c)
TOPSAPP_ENV = os.environ.get("COSEIS_TOPSAPP_ENV") or "topsapp"
TOPSAPP_CORES = os.environ.get("COSEIS_TOPSAPP_CORES") or "0-16"
PRECISE_CORES = os.environ.get("COSEIS_PRECISE_CORES") or "17-33"

# Notifications from the processing machine, which cannot send email: the precise runner writes
# them to OUTBOX_STAGING_DIR (untracked), run_coseis_precise.sh moves them to OUTBOX_DIR and
# pushes, and the GitHub Action emails and deletes them
OUTBOX_DIR = os.environ.get("COSEIS_OUTBOX_DIR") or os.path.join(TRACKING_DIR, "outbox")
OUTBOX_STAGING_DIR = os.environ.get("COSEIS_OUTBOX_STAGING_DIR") or os.path.join(
    OUTPUT_DIR, "outbox_pending"
)


def precise_queue_dir() -> str:
    """Queue of urgent-response products awaiting a precise-orbit rerun (one JSON per product)."""
    return os.path.join(ARCHIVE_DIR, "MANIFESTS", "precise_queue")


def catalog_path() -> str:
    """The archive's catalogue (aria_coseis.catalog), at the archive root."""
    return os.path.join(ARCHIVE_DIR, "catalog.json")


def get_recipients_from_env(var_name: str) -> list[str]:
    """
    Retrieves a list of emails from an environment variable.
    """
    env_val = os.getenv(var_name, "")
    # Split by comma and strip whitespace
    return [email.strip() for email in env_val.split(",") if email.strip()]


# Load recipients from environment variables
PRIMARY_RECIPIENTS = get_recipients_from_env("COSEIS_PRIMARY_RECIPIENTS")
SECONDARY_RECIPIENTS = get_recipients_from_env("COSEIS_SECONDARY_RECIPIENTS")


def output_path(filename: str) -> str:
    """Path for a run output file inside OUTPUT_DIR (created if needed)."""
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    return os.path.join(OUTPUT_DIR, filename)
