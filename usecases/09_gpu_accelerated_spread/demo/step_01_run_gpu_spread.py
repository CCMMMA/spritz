from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from sprtz.workflow import run_workflow

REPO_ROOT = Path(__file__).resolve().parents[3]
USECASES_ROOT = REPO_ROOT / "usecases"
COMMON_DIR = USECASES_ROOT / "common"
for path in (COMMON_DIR, USECASES_ROOT):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from plotting import add_plot_argument, plot_workflow_netcdfs  # noqa: E402

DEFAULT_CONFIG = REPO_ROOT / "examples" / "wildfire_scenario_parallel.json"
DEFAULT_OUTPUT = REPO_ROOT / "data" / "09_gpu_accelerated_spread" / "demo"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run the accelerated SpritzFire demo")
    parser.add_argument("--config", default=str(DEFAULT_CONFIG), help="Sprtz JSON configuration")
    parser.add_argument("--output-dir", default=str(DEFAULT_OUTPUT), help="output directory (default under data/)")
    parser.add_argument("--gpu-backend", default="auto", help="numpy, auto, cupy or numba_cuda (falls back to NumPy)")
    add_plot_argument(parser)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    workflow = run_workflow(args.config, out, backend="firefront", interchange="netcdf", gpu_backend=args.gpu_backend)
    if args.plot:
        plot_workflow_netcdfs(workflow, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
