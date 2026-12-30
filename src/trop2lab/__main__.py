"""Command line: run the experiments and write results/*.json."""

import os

# One thread per process: the experiments already use every core. Must come before NumPy.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import argparse  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

from .experiments import EXPERIMENTS  # noqa: E402


def main():
    parser = argparse.ArgumentParser(prog="trop2lab", description=__doc__)
    parser.add_argument("names", nargs="*", help=f"any of: {', '.join(EXPERIMENTS)}")
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    for name in args.names or EXPERIMENTS:
        if name not in EXPERIMENTS:
            parser.error(f"unknown experiment {name!r}")
        start = time.perf_counter()
        result = {"simulated_patients_only": True, "experiment": name} | EXPERIMENTS[name]()
        args.out.mkdir(parents=True, exist_ok=True)
        (args.out / f"{name}.json").write_text(json.dumps(result, indent=1) + "\n")
        print(f"{name}: {time.perf_counter() - start:.0f} s")


if __name__ == "__main__":
    main()
