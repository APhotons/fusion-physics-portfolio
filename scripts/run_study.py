"""Run a core study in an isolated copy, preserving the saved reference outputs."""
from pathlib import Path
import argparse
import datetime
import shutil
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=["equilibrium", "pic1d", "pic2d", "orbits"])
    args, driver_args = parser.parse_known_args()
    root = Path(__file__).resolve().parents[1]
    folder = {"equilibrium": "m2", "pic1d": "m4", "pic2d": "m6", "orbits": "m3"}[args.study]
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    destination = root / ".check-runs" / f"{args.study}-{stamp}"
    shutil.copytree(root / folder, destination,
                    ignore=shutil.ignore_patterns("__pycache__", "*.log"))
    print(f"Running {args.study} in {destination}", flush=True)
    return subprocess.call([sys.executable, "run_all.py", *driver_args], cwd=destination)


if __name__ == "__main__":
    raise SystemExit(main())
