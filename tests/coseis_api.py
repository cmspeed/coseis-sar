"""
The single place the tests import code under test from.

When a function moves between modules of the aria_coseis package, update its import here
and leave the tests unchanged.
"""

import sys
from pathlib import Path
from typing import Any, Callable, Dict, List

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC_DIR))

# Code under test. When a function moves to another module, update its import here only.
# `settings` is the module holding root_dir, TRACKING_DIR, LOCK_FILE and the recipients.
from aria_coseis import cli, precise  # noqa: E402
from aria_coseis import config as settings  # noqa: E402
from aria_coseis.aoi import make_aoi  # noqa: E402
from aria_coseis.modes import main_forward, main_historic, main_precise  # noqa: E402
from aria_coseis.notify import ascii_table_to_html, displayed, portable  # noqa: E402
from aria_coseis.optical import cdse as optical_cdse  # noqa: E402
from aria_coseis.optical import composites as optical_composites  # noqa: E402
from aria_coseis.optical import farfield as optical_farfield  # noqa: E402
from aria_coseis.optical import mosaic as optical_mosaic  # noqa: E402
from aria_coseis.optical import remosaic as optical_remosaic  # noqa: E402
from aria_coseis.optical import runs as optical_runs  # noqa: E402
from aria_coseis.optical import store as optical_store  # noqa: E402
from aria_coseis.optical.autorift_profiles import PROFILES as AUTORIFT_PROFILES  # noqa: E402
from aria_coseis.optical.autorift_profiles import (  # noqa: E402
    aligned_bounds,
    clipped_chip_sizes,
    driver_options,
    pixel_geometry,
    resolve_profile,
)
from aria_coseis.optical.jobs import make_optical_job_json  # noqa: E402
from aria_coseis.pipeline import process_earthquake  # noqa: E402
from aria_coseis.sar import coverage  # noqa: E402
from aria_coseis.sar import products as sar_products  # noqa: E402
from aria_coseis.sar.pairing import (  # noqa: E402
    find_reference_and_secondary_pairs,
    generate_pairs,
    make_job_json,
)
from aria_coseis.significance import check_significance  # noqa: E402
from aria_coseis.tracking import (  # noqa: E402
    add_to_tracker,
    check_tracker_for_updates,
    load_tracker,
)
from aria_coseis.usgs import parse_custom_eq_list  # noqa: E402
from aria_coseis.utils import convert_time, to_snake_case  # noqa: E402

__all__ = [
    "resolve_profile",
    "pixel_geometry",
    "optical_cdse",
    "optical_composites",
    "optical_farfield",
    "optical_mosaic",
    "optical_remosaic",
    "optical_runs",
    "driver_options",
    "clipped_chip_sizes",
    "aligned_bounds",
    "AUTORIFT_PROFILES",
    "SRC_DIR",
    "add_to_tracker",
    "ascii_table_to_html",
    "displayed",
    "portable",
    "check_significance",
    "check_tracker_for_updates",
    "cli",
    "convert_time",
    "coverage",
    "find_reference_and_secondary_pairs",
    "generate_pairs",
    "load_tracker",
    "main_forward",
    "main_historic",
    "main_precise",
    "precise",
    "sar_products",
    "make_aoi",
    "make_job_json",
    "make_optical_job_json",
    "optical_store",
    "parse_custom_eq_list",
    "process_earthquake",
    "run_cli",
    "settings",
    "to_snake_case",
]


def run_cli(argv: List[str]) -> List[Dict[str, Any]]:
    """
    Run the command-line entry point with `argv`, recording calls to
    main_forward/main_historic/main_precise instead of executing them.
    :return: list of {"func": name, "args": [...], "kwargs": {...}} in call order
    """
    calls: List[Dict[str, Any]] = []

    def recorder(name: str) -> Callable[..., None]:
        def record(*args: Any, **kwargs: Any) -> None:
            calls.append({"func": name, "args": list(args), "kwargs": kwargs})

        return record

    real = (cli.main_forward, cli.main_historic, cli.main_precise, sys.argv)
    cli.main_forward, cli.main_historic = recorder("main_forward"), recorder("main_historic")
    cli.main_precise = recorder("main_precise")
    sys.argv = ["coseis.py", *argv]
    try:
        cli.main()
    finally:
        cli.main_forward, cli.main_historic, cli.main_precise, sys.argv = real
    return calls
