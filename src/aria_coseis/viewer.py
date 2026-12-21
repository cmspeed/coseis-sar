"""
Viewer files of the archive's products: for each dataset in catalog.json, the images,
metadata.json and layers.json the viewer shows, made by the viewer repo's generator and written
under COSEIS_VIEWER_OUT in the layout of aria-share (pngs/ and pngs_urgent/, then event, dataset).

    python -m aria_coseis.viewer sync     make what is missing (does nothing unless the
                                          COSEIS_VIEWER_* settings are all set)
    python -m aria_coseis.viewer check    list what is missing
"""

from __future__ import annotations

import argparse
import contextlib
import fcntl
import json
import os
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path
from typing import Any

from aria_coseis import catalog, config

FOLDERS = {"archive": "pngs", "urgent": "pngs_urgent"}
IMAGES = {
    "sar": ["los.png", "wrapped.png", "wrapped_overlay.png", "range.png", "azimuth.png"],
    "optical": [
        "horizontal.png",
        "horizontal_overlay.png",
        "east.png",
        "north.png",
        "uncertainty.png",
    ],
}
TABLES = ["metadata.json", "layers.json"]


def dataset_id(product: dict[str, Any], sensor: str, product_set: str) -> str:
    """The viewer's name for a dataset (as generator/viewer_datasets.py in the viewer repo)."""
    title = product["path"].split("/")[2].rsplit("_", 1)[0]
    if sensor == "optical":
        return f"{title}-OPT"
    if product_set == "archive":
        return product["job"]["name"]
    return f"{title}-{product['orbit_direction'][0].upper()}{product['track']:03d}"


def configured() -> bool:
    return bool(config.VIEWER_GENERATOR and config.VIEWER_PYTHON and config.VIEWER_OUT)


def datasets(cat: dict[str, Any]) -> list[dict[str, str]]:
    """Every dataset of the catalogue, without those the viewer hides."""
    hidden_file = Path(config.VIEWER_GENERATOR) / "excluded_jobs.json"
    hidden = set(json.loads(hidden_file.read_text())) if hidden_file.exists() else set()
    found = []
    for event in cat["events"]:
        for product_set, sensor, p in catalog.all_products(event):
            did = dataset_id(p, sensor, product_set)
            if did not in hidden:
                found.append(
                    {"set": product_set, "sensor": sensor, "event": event["event_id"], "id": did}
                )
    return found


def missing_files(d: dict[str, str]) -> list[str]:
    folder = Path(config.VIEWER_OUT, FOLDERS[d["set"]], d["event"], d["id"])
    return [f for f in IMAGES[d["sensor"]] + TABLES if not (folder / f).exists()]


def commands(todo: list[dict[str, str]], cat_path: str) -> list[list[str]]:
    """The generator runs (as publish.py makes them): images per dataset, then the layer index."""
    py, gen = config.VIEWER_PYTHON, Path(config.VIEWER_GENERATOR)
    runs = []
    for d in todo:
        out = os.path.join(config.VIEWER_OUT, FOLDERS[d["set"]])
        if d["sensor"] == "sar":
            runs.append(
                [py, str(gen / "generate_pngs_from_catalog.py"), "--catalog", cat_path]
                + ["--set", d["set"], "--local-root"]
                + [os.path.join(config.ARCHIVE_DIR, "HISTORIC_EVENTS"), "--output-dir", out]
                + ["--only-job-id", d["id"]]
            )
        else:
            runs.append(
                [py, str(gen / "generate_optical_pngs.py"), "--mirror", config.ARCHIVE_DIR]
                + ["--catalog", cat_path, "--out", out, "--only", d["event"]]
            )
    for product_set, folder in FOLDERS.items():
        ids = [d["id"] for d in todo if d["set"] == product_set]
        if ids:
            runs.append(
                [py, str(gen / "build_layer_index.py"), "--mirror", config.ARCHIVE_DIR]
                + ["--catalog", cat_path, "--set", product_set]
                + ["--out", os.path.join(config.VIEWER_OUT, folder), "--only", *ids]
            )
    return runs


def environment() -> dict[str, str]:
    """The generator's pixi environment, as its activation would set it."""
    prefix = Path(config.VIEWER_PYTHON).parent.parent
    return {
        **os.environ,
        "GDAL_PAM_ENABLED": "NO",
        "PROJ_DATA": str(prefix / "share/proj"),
        "PROJ_LIB": str(prefix / "share/proj"),
        "GDAL_DATA": str(prefix / "share/gdal"),
    }


@contextlib.contextmanager
def locked() -> Iterator[bool]:
    """Held while generating; False (and not held) if another run is generating."""
    with open(config.VIEWER_LOCK_FILE, "w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            yield False
            return
        try:
            yield True
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)


def sync(only_check: bool = False, events: list[str] | None = None, limit: int = 0) -> int:
    """
    Make the missing viewer files of the datasets of `events` (default: all), at most `limit`
    datasets (0: no limit, so a run stays short). Returns the number still incomplete.
    """
    cat_path = config.catalog_path()
    with open(cat_path) as f:
        cat = json.load(f)
    todo = [d for d in datasets(cat) if missing_files(d) and (not events or d["event"] in events)]
    print(f"{len(todo)} datasets need viewer files")
    todo = todo[-limit:] if limit else todo  # the newest first matter most
    for d in todo:
        print(f"  {d['set']} {d['sensor']} {d['event']}/{d['id']}: {', '.join(missing_files(d))}")
    if only_check or not todo:
        return len(todo)
    for cmd in commands(todo, cat_path):
        result = subprocess.run(cmd, cwd=config.VIEWER_GENERATOR, env=environment())
        if result.returncode != 0:
            print(f"generator failed ({result.returncode}): {os.path.basename(cmd[1])}")
    left = [d for d in todo if missing_files(d)]
    for d in left:
        print(f"  still missing {d['event']}/{d['id']}: {', '.join(missing_files(d))}")
    print(f"{len(todo) - len(left)} datasets made, {len(left)} incomplete")
    return len(left)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("command", choices=["sync", "check"])
    ap.add_argument("--event", action="append", help="only this USGS event id (repeatable)")
    ap.add_argument(
        "--limit",
        type=int,
        default=config.VIEWER_LIMIT,
        help="make at most this many datasets per run, newest first (0: no limit)",
    )
    args = ap.parse_args(argv)
    if not configured():
        print(
            "COSEIS_VIEWER_GENERATOR, COSEIS_VIEWER_PYTHON and COSEIS_VIEWER_OUT not all set: skipped"
        )
        return 0
    with locked() as free:
        if not free:
            print("Another run is making viewer files: skipped")
            return 0
        return 1 if sync(args.command == "check", args.event, args.limit) else 0


if __name__ == "__main__":
    sys.exit(main())
