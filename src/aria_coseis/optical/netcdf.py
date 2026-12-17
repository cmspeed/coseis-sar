"""
COSEIS_OPT netCDF products from the optical store, placed beside the event's SAR products.

    python -m aria_coseis.optical.netcdf FOLDER [FOLDER ...] [--version V] [--store DIR]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from aria_coseis import config
from aria_coseis.sar.products import PRODUCTION_SET
from aria_coseis.utils import to_snake_case

PRODUCT_VERSION = "1.0.0"
STORE_VERSION = "v1-30m-combined-ff25"
CHUNKS = (512, 512)
STEP = 64  # true-east angle computed every STEP pixels, then interpolated
NAME_PREFIX = "S2-COSEIS_OPT-"


def geo_str(lon: float, lat: float) -> str:
    """South-west corner as in the SAR product names (isce2_topsapp.packaging.get_geo_str)."""
    lon_dir = "W" if lon <= 0 else "E"
    lat_dir = "N" if lat >= 0 else "S"
    return f"{abs(round(lon)):05d}{lon_dir}_{abs(round(lat)):05d}{lat_dir}"


def scene_hash(pre: list[str], post: list[str]) -> str:
    """Same construction as isce2_topsapp.packaging.get_gunw_hash_id (POST = reference)."""
    ids = json.dumps([" ".join(sorted(post)), " ".join(sorted(pre))]).encode("utf8")
    return hashlib.md5(ids).hexdigest()


def acquisition_date(scene: str) -> str:
    """YYYYMMDD of a Sentinel-2 scene name."""
    return scene.split("_")[2][:8]


def product_name(
    event: dict[str, Any], pre: list[str], post: list[str], west: float, south: float
) -> str:
    origin = event["time_utc"][:19].replace("-", "").replace(":", "")
    first_pre = min(map(acquisition_date, pre))
    last_post = max(map(acquisition_date, post))
    version = PRODUCT_VERSION.replace(".", "_")
    return (
        f"{NAME_PREFIX}{event['event_id']}-{origin}-{last_post}_{first_pre}-"
        f"{geo_str(west, south)}-{scene_hash(pre, post)[:4]}-v{version}"
    )


def rotate(dx: Any, dy: Any, angle: Any) -> tuple[Any, Any]:
    """(east, north) from grid components, angle = true east counter-clockwise from grid x.
    True east is (cos a, sin a) and true north (-sin a, cos a) in grid coordinates (conformal)."""
    import numpy as np

    east = dx * np.cos(angle) + dy * np.sin(angle)
    north = -dx * np.sin(angle) + dy * np.cos(angle)
    return east, north


def east_angle(crs: Any, gt: tuple[float, ...], nx: int, ny: int) -> Any:
    """Per pixel: angle (rad) of true east, counter-clockwise from the grid x axis. Measured
    numerically (a 10 m step east, projected to the grid) every STEP pixels, then interpolated."""
    import numpy as np
    from pyproj import Transformer
    from scipy.ndimage import map_coordinates

    ys = np.arange(0, ny + STEP, STEP).clip(max=ny - 1)
    xs = np.arange(0, nx + STEP, STEP).clip(max=nx - 1)
    gx, gy = np.meshgrid(gt[0] + (xs + 0.5) * gt[1], gt[3] + (ys + 0.5) * gt[5])
    inv = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    fwd = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    lon, lat = inv.transform(gx, gy)
    dlon = 10.0 / (111320.0 * np.cos(np.deg2rad(lat)))
    ex, ey = fwd.transform(lon + dlon, lat)
    coarse = np.arctan2(ey - gy, ex - gx)
    rows = np.interp(np.arange(ny), ys, np.arange(len(ys)))
    cols = np.interp(np.arange(nx), xs, np.arange(len(xs)))
    out = np.empty((ny, nx), np.float32)
    for r0 in range(0, ny, 2048):  # in blocks to bound memory
        rr, cc = np.meshgrid(rows[r0 : r0 + 2048], cols, indexing="ij")
        out[r0 : r0 + 2048] = map_coordinates(coarse, [rr, cc], order=1, mode="nearest")
    return out


def event_folder(event: dict[str, Any]) -> str:
    """<year>/<folder> of the event in HISTORIC_EVENTS: its SAR folder, else a new one."""
    root = Path(config.ARCHIVE_DIR) / PRODUCTION_SET
    hits = sorted(root.glob(f"*/*_{event['event_id']}"))
    if len(hits) > 1:
        raise RuntimeError(f"{event['event_id']}: several event folders: {hits}")
    if hits:
        return str(hits[0].relative_to(root))
    return f"{event['time_utc'][:4]}/{to_snake_case(event['title'])}_{event['event_id']}"


def store_inputs(store: Path, version: str, folder: str) -> dict[str, Any]:
    """The store's product of one event: its files, far-field record and input scenes."""
    pdir = store / "products" / version / folder
    run_info = json.loads((pdir / "run_info.json").read_text())
    far_field = run_info["far_field"]
    if not far_field.get("subtracted"):
        raise RuntimeError(f"{folder}: the far-field shift is not subtracted in {version}")
    composites = json.loads((store / "composites" / folder / "composites.json").read_text())

    def scenes(name: str) -> list[str]:
        rec = composites[name]
        while "scenes" not in rec:  # a reused composite points at the record holding its scenes
            rec = composites[rec["same_file_as"]]
        return rec["scenes"]

    pre: set[str] = set()
    post: set[str] = set()
    for inp in run_info["inputs"]:
        pre.update(scenes(inp["ref_name"]))
        post.update(scenes(inp["sec_name"]))
    return {
        "dir": pdir,
        "tif": pdir / run_info["deliverable"],
        "event": run_info["event_metadata"],
        "far_field": far_field,
        "pre": sorted(pre),
        "post": sorted(post),
    }


def build(folder: str, store: Path, version: str = STORE_VERSION) -> Path | None:
    """Write the netCDF product of one store folder; None if the archive already has it."""
    import netCDF4
    import numpy as np
    from osgeo import gdal
    from pyproj import CRS, Transformer

    gdal.UseExceptions()
    src = store_inputs(store, version, folder)
    event, far_field, pre, post = src["event"], src["far_field"], src["pre"], src["post"]

    ds = gdal.Open(str(src["tif"]))
    md = ds.GetMetadata()
    gt = ds.GetGeoTransform()
    nx, ny = ds.RasterXSize, ds.RasterYSize
    crs = CRS.from_wkt(ds.GetProjection())
    west, south, _, _ = Transformer.from_crs(crs, "EPSG:4326", always_xy=True).transform_bounds(
        gt[0], gt[3] + ny * gt[5], gt[0] + nx * gt[1], gt[3]
    )
    name = product_name(event, pre, post, west, south)
    out_dir = Path(config.ARCHIVE_DIR) / PRODUCTION_SET / event_folder(event) / name
    out = out_dir / f"{name}.nc"
    if out.exists():
        print(f"{folder}: {name} is already in the archive")
        return None

    bands = {ds.GetRasterBand(b).GetDescription(): b for b in (1, 2, 3)}
    dx = ds.GetRasterBand(bands["dx_m"]).ReadAsArray().astype(np.float32)
    dy = ds.GetRasterBand(bands["dy_m"]).ReadAsArray().astype(np.float32)
    sigma = ds.GetRasterBand(bands["sigma_h_m"]).ReadAsArray().astype(np.float32)
    angle = east_angle(crs, gt, nx, ny)
    east, north = rotate(dx, dy, angle)

    contributing = sorted(far_field["ruptures"], key=lambda r: r["time_utc"])
    attrs = {
        "Conventions": "CF-1.8",
        "title": f"COSEIS optical horizontal surface displacement: {event['title']}",
        "product_name": name,
        "product_type": "COSEIS_OPT",
        "product_version": PRODUCT_VERSION,
        "source": "Sentinel-2 L1C B8 composites (Copernicus Data Space), autoRIFT feature tracking",
        "history": f"{datetime.now(timezone.utc):%Y-%m-%dT%H:%M:%SZ} built from {src['tif'].name}",
        "usgs_event_id": event["event_id"],
        "usgs_event_title": event["title"],
        "usgs_event_url": event["url"],
        "event_time_utc": event["time_utc"],
        "event_magnitude": event["magnitude"],
        "event_longitude": event["longitude"],
        "event_latitude": event["latitude"],
        "event_depth_km": event["depth_km"],
        "first_pre_acquisition": min(map(acquisition_date, pre)),
        "last_post_acquisition": max(map(acquisition_date, post)),
        "pre_scenes": " ".join(pre),
        "post_scenes": " ".join(post),
        "contributing_events": json.dumps(
            [
                {k: r[k] for k in ("event_id", "magnitude", "time_utc", "longitude", "latitude")}
                for r in contributing
            ]
        ),
        "contributing_events_note": (
            "The product spans all earthquakes listed in contributing_events; their "
            "displacements are combined and cannot be separated."
        ),
        "far_field_shift_subtracted": "true",
        "far_field_distance_km": far_field["distance_km"],
        "far_field_shift_grid_xy_m": json.dumps(far_field["shift_m"]),
        "ruptures_geojson": (src["dir"] / far_field["rupture_file"]).read_text(),
        "grid_rotation_deg_range": json.dumps(
            [round(float(np.rad2deg(angle.min())), 3), round(float(np.rad2deg(angle.max())), 3)]
        ),
    }
    layers = (
        (
            "eastDisplacement",
            east,
            "Horizontal surface displacement, east component",
            "positive toward true east",
        ),
        (
            "northDisplacement",
            north,
            "Horizontal surface displacement, north component",
            "positive toward true north",
        ),
        (
            "horizontalUncertainty",
            sigma,
            "Estimated 1-sigma horizontal displacement uncertainty",
            "sqrt(sigma_east^2 + sigma_north^2); excludes biases common to all inputs",
        ),
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".nc.part")
    with netCDF4.Dataset(tmp, "w", format="NETCDF4") as nc:
        nc.setncatts(attrs)
        nc.setncatts({f"source_{k.lower()}": v for k, v in md.items() if k != "AREA_OR_POINT"})
        grp = nc.createGroup("science").createGroup("grids").createGroup("data")
        grp.createDimension("y", ny)
        grp.createDimension("x", nx)
        x = grp.createVariable("x", "f8", ("x",))
        x[:] = gt[0] + (np.arange(nx) + 0.5) * gt[1]
        x.setncatts(
            {"standard_name": "projection_x_coordinate", "long_name": "UTM easting", "units": "m"}
        )
        y = grp.createVariable("y", "f8", ("y",))
        y[:] = gt[3] + (np.arange(ny) + 0.5) * gt[5]
        y.setncatts(
            {"standard_name": "projection_y_coordinate", "long_name": "UTM northing", "units": "m"}
        )
        gm = grp.createVariable("crs", "i4")
        gm.setncatts(crs.to_cf())
        gm.setncatts({"spatial_ref": crs.to_wkt(), "GeoTransform": " ".join(map(str, gt))})
        for vname, data, long_name, description in layers:
            v = grp.createVariable(
                vname,
                "f4",
                ("y", "x"),
                zlib=True,
                complevel=4,
                shuffle=True,
                chunksizes=CHUNKS,
                fill_value=np.float32(np.nan),
            )
            v.setncatts(
                {
                    "long_name": long_name,
                    "description": description,
                    "units": "m",
                    "grid_mapping": "crs",
                    "coordinates": "y x",
                }
            )
            v[:] = data
    os.replace(tmp, out)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build COSEIS_OPT netCDF products for the archive.")
    ap.add_argument("folders", nargs="+", help="event folders of the optical store")
    ap.add_argument("--store", default=None, help="the optical store (default COSEIS_OPTICAL_DIR)")
    ap.add_argument("--version", default=STORE_VERSION, help="the store's product version")
    args = ap.parse_args(argv)
    store = Path(args.store or config.OPTICAL_DIR)
    for folder in args.folders:
        out = build(folder, store, args.version)
        if out:
            print(out, flush=True)
    print("List the new products with: python -m aria_coseis.catalog sync")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
