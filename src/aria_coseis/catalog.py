"""
The archive's catalogue, catalog.json at the archive root: every product, by earthquake, under
products.{archive,urgent}.{sar,optical}.

    python -m aria_coseis.catalog init --legacy FILE   one-time, from the 2026 SAR catalogue
    python -m aria_coseis.catalog sync                 add what the runners placed
    python -m aria_coseis.catalog check                compare with the archive tree
"""

from __future__ import annotations

import argparse
import contextlib
import fcntl
import glob
import json
import os
import re
import sys
from collections.abc import Iterator
from datetime import datetime, timezone
from typing import Any

import requests

from aria_coseis import config, sequence
from aria_coseis.sar.products import PRODUCTION_SET, URGENT_SET

SCHEMA_VERSION = "1.0.0"
SATELLITES = {
    "S1A": "Sentinel-1A",
    "S1B": "Sentinel-1B",
    "S1C": "Sentinel-1C",
    "S1D": "Sentinel-1D",
}
SAR_NAME = re.compile(
    r"^S1-COSEIS_SAR(?:_UR)?-(?P<direction>[AD])-R-(?P<track>\d{3})-tops-"
    r"(?P<post>\d{8})_(?P<pre>\d{8})-"
)
SAR_GLOB = {"archive": "S1-COSEIS_SAR-*", "urgent": "S1-COSEIS_SAR_UR-*"}
OPTICAL_GLOB = "S2-COSEIS_OPT-*"
SETS = {"archive": PRODUCTION_SET, "urgent": URGENT_SET}
EVENT_FIELDS = (
    "event_id",
    "title",
    "time",
    "magnitude",
    "latitude",
    "longitude",
    "depth_km",
    "pager_alert",
    "usgs_url",
    "folder",
)
FIELD_ORDER = (*EVENT_FIELDS, "mainshock_id", "relation", "note", "related_events", "products")
# Queue status of an urgent product without an archive product -> its archive_status
QUEUE_STATUS = {"pending": "pending", "failed": "pending", "done": "pending"}


# --- Files ---------------------------------------------------------------------------------------


@contextlib.contextmanager
def locked() -> Iterator[None]:
    """Held while the catalogue is read and rewritten (both runners sync)."""
    with open(config.CATALOG_LOCK_FILE, "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)


def load(path: str | None = None) -> dict[str, Any]:
    with open(path or config.catalog_path()) as f:
        return json.load(f)


def save(catalog: dict[str, Any], path: str | None = None) -> bool:
    """Write the catalogue (events in time order) if it changed; True if it was written."""
    path = path or config.catalog_path()
    catalog["events"].sort(key=lambda e: (e["time"], e["event_id"]))
    if os.path.exists(path):
        old = load(path)
        if {**old, "updated": None} == {**catalog, "updated": None}:
            return False
    catalog["updated"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    tmp = path + ".part"
    with open(tmp, "w") as f:
        json.dump(catalog, f, indent=1, ensure_ascii=False)
        f.write("\n")
    os.replace(tmp, path)
    return True


def empty_catalog() -> dict[str, Any]:
    return {
        "schema_version": SCHEMA_VERSION,
        "updated": None,
        "base_url": config.ARCHIVE_URL,
        "events": [],
    }


# --- Small helpers -------------------------------------------------------------------------------


def iso(ms: float) -> str:
    """USGS milliseconds since the epoch -> ISO 8601 UTC (seconds)."""
    return datetime.fromtimestamp(ms / 1000, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def to_ms(stamp: str) -> float:
    """ISO 8601 UTC, or the 2026 catalogue's 'YYYY-MM-DD HH:MM:SS UTC' -> ms since the epoch."""
    text = stamp.replace(" UTC", "").replace("Z", "").replace(" ", "T")[:19]
    when = datetime.strptime(text, "%Y-%m-%dT%H:%M:%S").replace(tzinfo=timezone.utc)
    return when.timestamp() * 1000


def day(compact: str) -> str:
    """YYYYMMDD -> YYYY-MM-DD"""
    return f"{compact[:4]}-{compact[4:6]}-{compact[6:8]}"


def url(path: str) -> str:
    return config.ARCHIVE_URL + path


def product_files(rel_dir: str) -> tuple[str, str]:
    """(.nc, .png) of a product folder, relative to the archive root."""
    name = os.path.basename(rel_dir)
    return f"{rel_dir}/{name}.nc", f"{rel_dir}/{name}.png"


def tree_products(pattern: str, product_set: str) -> list[str]:
    """Product folders (relative to the archive root) in one set of the tree."""
    root = config.ARCHIVE_DIR
    found = glob.glob(os.path.join(root, product_set, "*", "*", pattern, ""))
    return sorted(os.path.relpath(p, root) for p in found)


def owner_of(rel_dir: str) -> str:
    """Event id of a product's folder: <set>/<year>/<title>_<event id>/<name>."""
    return rel_dir.split("/")[2].rsplit("_", 1)[1]


def folder_of(rel_dir: str) -> str:
    return "/".join(rel_dir.split("/")[1:3])


def products_of(event: dict[str, Any], product_set: str, sensor: str) -> list[dict[str, Any]]:
    return event.get("products", {}).get(product_set, {}).get(sensor, [])


def set_products(
    event: dict[str, Any], product_set: str, sensor: str, items: list[dict[str, Any]]
) -> None:
    """Replace one list of an event's products (empty lists and sets are left out)."""
    products = event.setdefault("products", {})
    group = products.setdefault(product_set, {})
    if items:
        group[sensor] = sorted(items, key=lambda p: (p.get("orbit_direction", ""), p["name"]))
    else:
        group.pop(sensor, None)
    if not group:
        products.pop(product_set)
    if not products:
        event.pop("products")


def all_products(event: dict[str, Any]) -> Iterator[tuple[str, str, dict[str, Any]]]:
    for product_set, group in event.get("products", {}).items():
        for sensor, items in group.items():
            for p in items:
                yield product_set, sensor, p


# --- Reading products ----------------------------------------------------------------------------


def _text(value: Any) -> str:
    if hasattr(value, "tolist"):
        value = value.tolist()
    if isinstance(value, list):
        value = value[0] if len(value) == 1 else b"".join(value)
    return value.decode() if isinstance(value, bytes) else str(value)


def read_sar(nc_path: str) -> dict[str, Any]:
    """bbox and the orbit type of each date, from a COSEIS_SAR product."""
    import h5py

    with h5py.File(nc_path, "r") as f:
        wkt = b"".join(f["productBoundingBox"][0]).decode()
        meta = "science/radarMetaData/inputSLC"
        orbits = {
            "pre": _text(f[f"{meta}/secondary/orbitType"][()]),
            "post": _text(f[f"{meta}/reference/orbitType"][()]),
        }
    nums = [float(x) for x in re.sub(r"[A-Z()]", " ", wkt).replace(",", " ").split()]
    lons, lats = nums[0::2], nums[1::2]
    return {"bbox": [min(lons), min(lats), max(lons), max(lats)], "orbits": orbits}


def read_optical(nc_path: str) -> dict[str, Any]:
    """The attributes the catalogue lists, and the bbox, from a COSEIS_OPT product."""
    import h5py
    from pyproj import CRS, Transformer

    with h5py.File(nc_path, "r") as f:
        attrs = {k: _text(v) for k, v in f.attrs.items()}
        grid = f["science/grids/data"]
        x, y = grid["x"][()], grid["y"][()]
        crs = CRS.from_wkt(_text(grid["crs"].attrs["spatial_ref"]))
    half_x, half_y = abs(x[1] - x[0]) / 2, abs(y[1] - y[0]) / 2
    west, south, east, north = Transformer.from_crs(
        crs, "EPSG:4326", always_xy=True
    ).transform_bounds(x.min() - half_x, y.min() - half_y, x.max() + half_x, y.max() + half_y)
    attrs["bbox"] = [round(v, 6) for v in (west, south, east, north)]
    attrs["resolution_m"] = round(float(abs(x[1] - x[0])), 3)
    return attrs


def usgs_event(event_id: str) -> dict[str, Any] | None:
    """The event as USGS describes it now, in the catalogue's fields (without folder); None if USGS
    cannot be reached or has no such event."""
    try:
        res = requests.get(
            config.USGS_api_alltime, params={"eventid": event_id, "format": "geojson"}, timeout=60
        )
        res.raise_for_status()
        feature = res.json()
        p, (lon, lat, depth) = feature["properties"], feature["geometry"]["coordinates"]
    except (requests.RequestException, KeyError, ValueError, TypeError) as e:
        print(f"  USGS: no answer for {event_id} ({e})")
        return None
    return {
        "event_id": event_id,
        "title": p["title"],
        "time": iso(p["time"]),
        "magnitude": p["mag"],
        "latitude": lat,
        "longitude": lon,
        "depth_km": round(depth),
        "pager_alert": p.get("alert"),
        "usgs_url": p["url"],
    }


# --- Product entries -----------------------------------------------------------------------------


def sar_product(
    rel_dir: str,
    job: dict[str, Any],
    read: dict[str, Any],
    contributing: list[dict[str, str]],
    esd: bool = False,
) -> dict[str, Any]:
    """A SAR product entry. read: read_sar's result."""
    name = os.path.basename(rel_dir)
    m = SAR_NAME.match(name)
    if m is None:
        raise ValueError(f"Not a COSEIS_SAR product name: {name}")
    nc, png = product_files(rel_dir)
    params = job["job_parameters"]
    entry = {
        "name": name,
        "path": nc,
        "url": url(nc),
        "browse_url": url(png) if os.path.exists(os.path.join(config.ARCHIVE_DIR, png)) else None,
        "orbit_direction": "ascending" if m["direction"] == "A" else "descending",
        "track": int(m["track"]),
        "pre_date": day(m["pre"]),
        "post_date": day(m["post"]),
        "satellites": {
            "pre": SATELLITES[params["secondary_granules"][0][:3]],
            "post": SATELLITES[params["granules"][0][:3]],
        },
        "orbits": read["orbits"],
        "esd": esd,
        "bbox": read["bbox"],
        "contributing_events": contributing,
        "job": job,
    }
    if entry["browse_url"] is None:
        del entry["browse_url"]
    return entry


def optical_product(
    rel_dir: str, attrs: dict[str, Any], quakes: dict[str, dict[str, Any]]
) -> dict[str, Any]:
    """An optical product entry. attrs: read_optical's result."""
    nc, _ = product_files(rel_dir)

    def dates(scenes: str) -> list[str]:
        days = sorted(s.split("_")[2][:8] for s in scenes.split())
        return [day(days[0]), day(days[-1])]

    listed = json.loads(attrs["contributing_events"])
    for r in listed:
        quakes.setdefault(
            r["event_id"],
            {
                "magnitude": r["magnitude"],
                "time_ms": to_ms(r["time_utc"]),
                "latitude": r["latitude"],
                "longitude": r["longitude"],
            },
        )
    ids = sorted((r["event_id"] for r in listed), key=lambda q: (quakes[q]["time_ms"], q))
    return {
        "name": os.path.basename(rel_dir),
        "path": nc,
        "url": url(nc),
        "resolution_m": attrs["resolution_m"],
        "pre_dates": dates(attrs["pre_scenes"]),
        "post_dates": dates(attrs["post_scenes"]),
        "recipes": attrs.get("source_composite_recipe", "").split(" + "),
        "far_field_shift_subtracted": attrs.get("far_field_shift_subtracted") == "true",
        "bbox": attrs["bbox"],
        "contributing_events": sequence.roles(ids, quakes),
    }


# --- Converting the 2026 catalogue ---------------------------------------------------------------


def convert_event(old: dict[str, Any]) -> dict[str, Any]:
    """An event of the 2026 catalogue in the new fields (without its products)."""
    epi = old["epicenter"]
    event = {
        "event_id": epi["eventid"],
        "title": old["title"],
        "time": iso(to_ms(old["time"])),
        "magnitude": epi["magnitude"],
        "latitude": epi["latitude"],
        "longitude": epi["longitude"],
        "depth_km": epi["depth_km"],
        "pager_alert": epi.get("pager_alert"),
        "usgs_url": epi["usgs_event_url"],
    }
    if old.get("folder"):
        event["folder"] = old["folder"]
    if old.get("mainshock"):
        event["mainshock_id"] = old["mainshock"]
        event["relation"] = old["relation"]
        if old.get("review_note"):
            event["note"] = old["review_note"]
    related = [
        {
            "event_id": r["eventid"],
            "title": r["title"],
            "magnitude": r["magnitude"],
            "time": iso(to_ms(r["time"])),
            "relation": r["relation"],
            "hours_from_mainshock": r["hours_from_mainshock"],
            "distance_km": r["epicentre_distance_km"],
            "products_containing": r["products_containing_it"],
            **({"note": r["review_note"]} if r.get("review_note") else {}),
        }
        for r in old.get("related_events", [])
    ]
    if related:
        event["related_events"] = related
    return event


def convert_job(old_job: dict[str, Any], event_id: str) -> tuple[str, dict[str, Any]]:
    """(product folder, job) of a job of the 2026 catalogue."""
    nc_url = old_job["downloads"]["product_nc_url"]
    if not nc_url.startswith(config.ARCHIVE_URL):
        raise ValueError(f"Not an archive URL: {nc_url}")
    rel_dir = os.path.dirname(nc_url[len(config.ARCHIVE_URL) :])
    job = {
        "name": old_job["original_job_name"],
        "job_type": old_job["job_type"],
        "event_id": event_id,
        "job_parameters": old_job["job_parameters"],
    }
    return rel_dir, job


def init(legacy_path: str) -> dict[str, Any]:
    """The catalogue from the 2026 SAR catalogue (archived products are left out), then synced."""
    with open(legacy_path) as f:
        legacy = json.load(f)
    catalog = empty_catalog()
    for old in legacy:
        event = convert_event(old)
        items = []
        for old_job in old.get("jobs", []):
            rel_dir, job = convert_job(old_job, event["event_id"])
            nc, _ = product_files(rel_dir)
            read = read_sar(os.path.join(config.ARCHIVE_DIR, nc))
            contributing = [
                {"event_id": c["eventid"], "role": c["role"]}
                for c in old_job.get("contributing_events", [])
            ]
            items.append(sar_product(rel_dir, job, read, contributing, bool(old_job.get("esd"))))
        set_products(event, "archive", "sar", items)
        catalog["events"].append(event)
    sync(catalog)
    return catalog


# --- Sync ----------------------------------------------------------------------------------------


def quake_of(event: dict[str, Any]) -> dict[str, Any]:
    return {
        "magnitude": event["magnitude"],
        "time_ms": to_ms(event["time"]),
        "latitude": event["latitude"],
        "longitude": event["longitude"],
    }


def load_queue() -> list[dict[str, Any]]:
    entries = []
    for path in sorted(glob.glob(os.path.join(config.precise_queue_dir(), "*.json"))):
        with open(path) as f:
            entries.append(json.load(f))
    return entries


class Syncer:
    """One sync: the catalogue's events by id, USGS lookups and the problems found."""

    def __init__(self, catalog: dict[str, Any]) -> None:
        self.catalog = catalog
        self.events = {e["event_id"]: e for e in catalog["events"]}
        self.quakes = {eid: quake_of(e) for eid, e in self.events.items()}
        self.new_events: set[str] = set()
        self.problems: list[str] = []

    def event(self, event_id: str, rel_dir: str | None = None) -> dict[str, Any] | None:
        """The catalogue's event (added from USGS if new); None while USGS cannot say."""
        if event_id not in self.events:
            info = usgs_event(event_id)
            if info is None:
                return None
            self.events[event_id] = info
            self.catalog["events"].append(info)
            self.quakes[event_id] = quake_of(info)
            self.new_events.add(event_id)
        event = self.events[event_id]
        if rel_dir and "folder" not in event:
            event["folder"] = folder_of(rel_dir)
        return event

    def prefetch(self, queue: list[dict[str, Any]]) -> None:
        """Every event the queue names, before any product's earthquakes are worked out (so the
        result does not depend on the order the events were first seen)."""
        ids = set()
        for q in queue:
            ids.update(e["event_id"] for e in q["events"])
            ids.add(owner_of(q["urgent_product"]))
            if q.get("production", {}).get("product"):
                ids.add(owner_of(q["production"]["product"]))
        for event_id in sorted(ids):
            self.event(event_id)

    def contributing(
        self, job: dict[str, Any], bbox: list[float], made_for: list[str]
    ) -> list[dict[str, str]]:
        params = job["job_parameters"]
        window = sequence.window_ms(params["granules"], params["secondary_granules"])
        ids = sequence.contained(self.quakes, window, tuple(bbox), made_for)
        return sequence.roles(ids, self.quakes)

    def read(self, rel_dir: str, known: dict[str, dict[str, Any]]) -> dict[str, Any]:
        """read_sar of a product, reusing what the catalogue already holds for that path."""
        nc, _ = product_files(rel_dir)
        if nc in known and "bbox" in known[nc] and "orbits" in known[nc]:
            return {"bbox": known[nc]["bbox"], "orbits": known[nc]["orbits"]}
        return read_sar(os.path.join(config.ARCHIVE_DIR, nc))

    def archive_sar(self, queue: list[dict[str, Any]]) -> None:
        """Archive SAR products in the tree that the catalogue lacks, from the queue."""
        listed = {
            p["path"] for e in self.events.values() for p in products_of(e, "archive", "sar")
        }
        made = {
            q["production"]["product"]: q
            for q in queue
            if q.get("production", {}).get("product") and q["production"].get("job")
        }
        for rel_dir in tree_products(SAR_GLOB["archive"], PRODUCTION_SET):
            nc, _ = product_files(rel_dir)
            if nc in listed:
                continue
            q = made.get(rel_dir)
            if q is None:
                self.problems.append(f"{nc}: in the tree, but neither listed nor in the queue")
                continue
            event = self.event(owner_of(rel_dir), rel_dir)
            if event is None:
                continue
            job = q["production"]["job"]
            read = self.read(rel_dir, {})
            contributing = self.contributing(job, read["bbox"], [event["event_id"]])
            items = products_of(event, "archive", "sar") + [
                sar_product(rel_dir, job, read, contributing)
            ]
            set_products(event, "archive", "sar", items)
            listed.add(nc)
            print(f"  added {nc}")

    def archive_index(self) -> dict[tuple[str, str, int], tuple[str, dict[str, Any]]]:
        """Archive SAR products by (earthquake inside it, orbit direction, track)."""
        index: dict[tuple[str, str, int], tuple[str, dict[str, Any]]] = {}
        for eid, event in self.events.items():
            for p in products_of(event, "archive", "sar"):
                inside = [c["event_id"] for c in p["contributing_events"]] or [eid]
                for q in inside:
                    index.setdefault((q, p["orbit_direction"], p["track"]), (eid, p))
        return index

    def urgent_sar(self, queue: list[dict[str, Any]]) -> None:
        """Rebuild every event's urgent SAR products from the queue."""
        known = {
            p["path"]: p for e in self.events.values() for p in products_of(e, "urgent", "sar")
        }
        index = self.archive_index()
        rebuilt: dict[str, list[dict[str, Any]]] = {}
        in_queue = set()
        for q in queue:
            rel_dir = q["urgent_product"]
            nc, _ = product_files(rel_dir)
            in_queue.add(rel_dir)
            if not os.path.exists(os.path.join(config.ARCHIVE_DIR, nc)):
                self.problems.append(f"{nc}: in the queue, but not in the tree")
                continue
            made_for = [e["event_id"] for e in q["events"]]
            if any(self.event(eid) is None for eid in made_for):
                if nc in known:  # USGS unreachable: keep the entry as it was
                    rebuilt.setdefault(owner_of(rel_dir), []).append(known[nc])
                continue
            owner = self.event(owner_of(rel_dir), rel_dir)
            if owner is None:
                continue
            read = self.read(rel_dir, known)
            product = sar_product(
                rel_dir, q["job"], read, self.contributing(q["job"], read["bbox"], made_for)
            )
            product.update(self.archive_link(q, product, index))
            rebuilt.setdefault(owner["event_id"], []).append(product)
        for rel_dir in tree_products(SAR_GLOB["urgent"], URGENT_SET):
            if rel_dir not in in_queue:
                self.problems.append(f"{product_files(rel_dir)[0]}: in the tree, not in the queue")
        for eid, event in self.events.items():
            set_products(event, "urgent", "sar", rebuilt.get(eid, []))

    def archive_link(
        self,
        q: dict[str, Any],
        product: dict[str, Any],
        index: dict[tuple[str, str, int], tuple[str, dict[str, Any]]],
    ) -> dict[str, Any]:
        """archive_status (and archive_product) of an urgent product: the archive product on the
        same track that contains its event, else the one of the largest earthquake inside it."""
        inside = [c["event_id"] for c in product["contributing_events"]]
        owner = owner_of(os.path.dirname(product["path"]))
        order = [owner] + sorted(
            inside,
            key=lambda c: (self.quakes[c]["magnitude"] or 0, self.quakes[c]["time_ms"]),
            reverse=True,
        )
        for c in order:
            hit = index.get((c, product["orbit_direction"], product["track"]))
            if hit:
                eid, p = hit
                return {
                    "archive_status": "available",
                    "archive_product": {
                        "event_id": eid,
                        "sensor": "sar",
                        "name": p["name"],
                        "path": p["path"],
                        "same_pair": (p["pre_date"], p["post_date"])
                        == (product["pre_date"], product["post_date"]),
                    },
                }
        return {"archive_status": QUEUE_STATUS.get(q["status"], "not_planned")}

    def archive_optical(self) -> None:
        """Rebuild every event's archive optical products from the files in the tree."""
        known = {
            p["path"]: p
            for e in self.events.values()
            for p in products_of(e, "archive", "optical")
        }
        rebuilt: dict[str, list[dict[str, Any]]] = {}
        for rel_dir in tree_products(OPTICAL_GLOB, PRODUCTION_SET):
            nc, _ = product_files(rel_dir)
            event = self.event(owner_of(rel_dir), rel_dir)
            if event is None:
                if nc in known:
                    rebuilt.setdefault(owner_of(rel_dir), []).append(known[nc])
                continue
            if nc in known:
                product = known[nc]
            else:
                product = optical_product(
                    rel_dir, read_optical(os.path.join(config.ARCHIVE_DIR, nc)), self.quakes
                )
                print(f"  added {nc}")
            rebuilt.setdefault(event["event_id"], []).append(product)
        for eid, event in self.events.items():
            set_products(event, "archive", "optical", rebuilt.get(eid, []))

    def sequences(self) -> None:
        """Every earthquake inside a product is listed. Events without products point to the
        event holding them;
        an event that only had products that moved away is dropped. New events get their
        related earthquakes."""
        holders: dict[str, list[str]] = {}
        for eid, event in self.events.items():
            for _, _, p in all_products(event):
                for c in p["contributing_events"]:
                    if c["event_id"] != eid:
                        holders.setdefault(c["event_id"], []).append(eid)
        for eid in sorted(set(holders) - set(self.events)):  # contained but not yet listed
            if self.event(eid):
                self.new_events.discard(eid)
        for eid in list(self.events):
            event = self.events[eid]
            if event.get("products") or event.get("mainshock_id"):
                continue
            if eid in holders:
                main = sequence.mainshock(set(holders[eid]), self.quakes)
                event["mainshock_id"] = main
                event["relation"] = sequence.relation(self.quakes[eid], self.quakes[main])
            else:
                del self.events[eid]
                self.catalog["events"].remove(event)
        for eid in self.new_events & set(self.events):
            self.related(self.events[eid])

    def related(self, event: dict[str, Any]) -> None:
        """related_events of an event: the other earthquakes inside its products."""
        eid = event["event_id"]
        counts: dict[str, int] = {}
        for _, _, p in all_products(event):
            for c in p["contributing_events"]:
                if c["event_id"] != eid:
                    counts[c["event_id"]] = counts.get(c["event_id"], 0) + 1
        main = sequence.mainshock({eid, *counts}, self.quakes)
        out = []
        for q, n in counts.items():
            other = self.events.get(q)
            quake = self.quakes[q]
            out.append(
                {
                    "event_id": q,
                    "title": other["title"] if other else None,
                    "magnitude": quake["magnitude"],
                    "time": iso(quake["time_ms"]),
                    "relation": "mainshock"
                    if q == main
                    else sequence.relation(quake, self.quakes[main]),
                    "hours_from_mainshock": round(
                        (quake["time_ms"] - self.quakes[main]["time_ms"]) / 3.6e6, 1
                    ),
                    "distance_km": round(
                        sequence.distance_km(
                            quake["latitude"],
                            quake["longitude"],
                            self.quakes[main]["latitude"],
                            self.quakes[main]["longitude"],
                        )
                    ),
                    "products_containing": n,
                }
            )
        if out:
            event["related_events"] = sorted(out, key=lambda r: r["hours_from_mainshock"])
        else:
            event.pop("related_events", None)


def sync(catalog: dict[str, Any]) -> list[str]:
    """Bring the catalogue up to date with the tree and the precise-orbit queue (in place).
    Returns the problems found (products that cannot be listed)."""
    s = Syncer(catalog)
    queue = load_queue()
    s.prefetch(queue)
    s.archive_sar(queue)
    s.urgent_sar(queue)
    s.archive_optical()
    s.sequences()
    for event in catalog["events"]:  # the fields in their documented order
        ordered = {k: event[k] for k in FIELD_ORDER if k in event}
        ordered.update({k: v for k, v in event.items() if k not in ordered})
        event.clear()
        event.update(ordered)
    return s.problems


# --- Check ---------------------------------------------------------------------------------------


def check(catalog: dict[str, Any]) -> list[str]:
    """Every product file of the tree listed exactly once, and every listed file in the tree."""
    problems = []
    listed: dict[str, int] = {}
    for event in catalog["events"]:
        for product_set, sensor, p in all_products(event):
            listed[p["path"]] = listed.get(p["path"], 0) + 1
            if p["url"] != url(p["path"]):
                problems.append(f"{p['path']}: url {p['url']}")
            if not p["path"].startswith(SETS[product_set] + "/"):
                problems.append(f"{p['path']}: listed under {product_set}")
            for key in ("path", "browse_url"):
                rel = p.get(key)
                if rel and key == "browse_url":
                    rel = rel[len(config.ARCHIVE_URL) :]
                if rel and not os.path.exists(os.path.join(config.ARCHIVE_DIR, rel)):
                    problems.append(f"{rel}: listed, not in the tree")
        if not event.get("products") and not event.get("mainshock_id"):
            problems.append(f"{event['event_id']}: neither products nor a mainshock_id")
    in_tree = []
    for product_set, sensor_globs in (
        (PRODUCTION_SET, (SAR_GLOB["archive"], OPTICAL_GLOB)),
        (URGENT_SET, (SAR_GLOB["urgent"],)),
    ):
        for pattern in sensor_globs:
            in_tree += [product_files(r)[0] for r in tree_products(pattern, product_set)]
    for nc in in_tree:
        if listed.get(nc, 0) != 1:
            problems.append(f"{nc}: listed {listed.get(nc, 0)} times")
    return problems


# --- Command line --------------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    p_init = sub.add_parser("init", help="convert the 2026 SAR catalogue (one-time)")
    p_init.add_argument("--legacy", required=True, help="the 2026 catalogue (JSON)")
    p_init.add_argument("--force", action="store_true", help="replace an existing catalogue")
    sub.add_parser("sync", help="add what the runners placed")
    sub.add_parser("check", help="compare the catalogue with the tree")
    args = ap.parse_args(argv)

    path = config.catalog_path()
    with locked():
        if args.command == "init":
            if os.path.exists(path) and not args.force:
                print(f"{path} exists (use --force to replace it)")
                return 1
            catalog = init(args.legacy)
            problems = check(catalog)
        elif args.command == "sync":
            if not os.path.exists(path):
                print(f"No catalogue at {path}: run init first")
                return 1
            catalog = load(path)
            problems = sync(catalog)
        else:
            catalog = load(path)
            problems = check(catalog)
        if args.command != "check" and save(catalog, path):
            print(f"Wrote {path}")
    n = sum(1 for e in catalog["events"] for _ in all_products(e))
    print(f"{len(catalog['events'])} events, {n} products, {len(problems)} problems")
    for problem in problems:
        print(f"  {problem}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
