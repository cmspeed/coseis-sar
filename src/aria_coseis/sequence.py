"""
Which earthquakes a product contains, and how the earthquakes of a sequence relate to its
mainshock (the largest; ties: the later one).
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from datetime import datetime, timezone
from typing import Any

WELLS_COPPERSMITH = (-3.22, 0.69)  # log10(surface rupture length, km) = a + b M (all slip types)
MARGIN_KM = 30.0
DOUBLET_DM = 0.3
EARTH_RADIUS_KM = 6371.0

Bbox = tuple[float, float, float, float]  # (west, south, east, north), degrees


def reach_km(magnitude: float) -> float:
    """How far from a footprint an epicentre can lie and still be in the product."""
    a, b = WELLS_COPPERSMITH
    return 10 ** (a + b * magnitude) + MARGIN_KM


def distance_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Great-circle distance between two points."""
    p1, p2 = math.radians(lat1), math.radians(lat2)
    h = (
        math.sin((p2 - p1) / 2) ** 2
        + math.cos(p1) * math.cos(p2) * math.sin(math.radians(lon2 - lon1) / 2) ** 2
    )
    return 2 * EARTH_RADIUS_KM * math.asin(math.sqrt(h))


def distance_to_bbox_km(lat: float, lon: float, bbox: Bbox) -> float:
    """Distance from a point to the nearest point of a lon/lat box (0 inside)."""
    west, south, east, north = bbox
    return distance_km(lat, lon, min(max(lat, south), north), min(max(lon, west), east))


def scene_ms(scene: str, end: bool = False) -> float:
    """Start (or end) time of a Sentinel-1 SLC from its name, in ms since the epoch (UTC)."""
    stamp = scene[33:48] if end else scene[17:32]
    when = datetime.strptime(stamp, "%Y%m%dT%H%M%S").replace(tzinfo=timezone.utc)
    return when.timestamp() * 1000


def window_ms(post_scenes: Iterable[str], pre_scenes: Iterable[str]) -> tuple[float, float]:
    """(end of the last pre-event SLC, start of the first post-event SLC) of a SAR pair."""
    return max(scene_ms(s, end=True) for s in pre_scenes), min(scene_ms(s) for s in post_scenes)


def contains(quake: dict[str, Any], window: tuple[float, float], bbox: Bbox) -> bool:
    t0, t1 = window
    return t0 <= quake["time_ms"] <= t1 and distance_to_bbox_km(
        quake["latitude"], quake["longitude"], bbox
    ) <= reach_km(quake["magnitude"] or 0)


def contained(
    quakes: dict[str, dict[str, Any]],
    window: tuple[float, float],
    bbox: Bbox,
    made_for: Iterable[str] = (),
) -> list[str]:
    """Ids of the earthquakes in a product, in time order. made_for: the events it was made for
    (in when the window brackets them)."""
    t0, t1 = window
    ids = {q for q, v in quakes.items() if contains(v, window, bbox)}
    ids |= {q for q in made_for if q in quakes and t0 <= quakes[q]["time_ms"] <= t1}
    return sorted(ids, key=lambda q: (quakes[q]["time_ms"], q))


def mainshock(ids: Iterable[str], quakes: dict[str, dict[str, Any]]) -> str:
    """The largest earthquake (ties: the later one)."""
    return max(ids, key=lambda q: (quakes[q]["magnitude"] or 0, quakes[q]["time_ms"]))


def relation(quake: dict[str, Any], main: dict[str, Any]) -> str:
    """How an earthquake relates to the mainshock of its sequence (not the mainshock itself)."""
    if abs((quake["magnitude"] or 0) - (main["magnitude"] or 0)) <= DOUBLET_DM:
        return "doublet partner"
    return "foreshock" if quake["time_ms"] < main["time_ms"] else "aftershock"


def roles(ids: list[str], quakes: dict[str, dict[str, Any]]) -> list[dict[str, str]]:
    """[{"event_id", "role"}] for the earthquakes of one product: its mainshock, and how each of the
    others relates to it."""
    if not ids:
        return []
    main = mainshock(ids, quakes)
    return [
        {
            "event_id": q,
            "role": "mainshock" if q == main else relation(quakes[q], quakes[main]),
        }
        for q in ids
    ]
