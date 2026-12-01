from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from sprtz.config import load_config
from sprtz.models import spritzmet

REPO_ROOT = Path(__file__).resolve().parents[3]
USECASES_ROOT = REPO_ROOT / "usecases"
COMMON_DIR = USECASES_ROOT / "common"
for path in (COMMON_DIR, USECASES_ROOT):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from plotting import add_plot_argument, plot_netcdf_if_available  # noqa: E402

DEFAULT_CONFIG = REPO_ROOT / "examples" / "backward_plume.json"
DEFAULT_OUTPUT = REPO_ROOT / "data" / "10_backward_plume_origin" / "demo"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Prepare meteorology for the backward plume demo")
    parser.add_argument("--config", default=str(DEFAULT_CONFIG), help="Sprtz JSON configuration")
    parser.add_argument("--output-dir", default=str(DEFAULT_OUTPUT), help="output directory (default under data/)")
    add_plot_argument(parser)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    meteo = out / "meteo.nc"
    spritzmet.run(load_config(args.config), meteo, "netcdf")
    if args.plot:
        plot_netcdf_if_available(meteo, out / "meteo_map.png", variable="wind_speed", title="Backward Plume Meteorology")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
