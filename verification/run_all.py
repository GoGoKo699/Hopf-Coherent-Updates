"""Check navigation first, then run every numerical script in its own interpreter."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys
from threading import Event


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4,
                        help="maximum concurrent numerical scripts (default 4, use 1 for serial)")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if not __debug__:
        sys.exit("Checks need assertions. Unset PYTHONOPTIMIZE and run without -O.")
    here = Path(__file__).resolve().parent
    checks = sorted(here.glob("verify_*.py"))
    if not checks:
        sys.exit("No numerical checks found.")
    env = os.environ.copy()
    # A parent started with -E or -I can ignore a setting its children would read.
    env.pop("PYTHONOPTIMIZE", None)
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env.setdefault(name, "1")

    # Stop queued checks as soon as a child fails, even if an earlier script
    # is still running. Keep each script's output together in discovery order.
    failed = Event()

    def run(check):
        if failed.is_set():
            return None
        result = subprocess.run([sys.executable, str(check)], cwd=here.parent, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if result.returncode:
            failed.set()
        return result

    def report(check, result):
        print(f"Running {check.name}", flush=True)
        print(result.stdout, end="", flush=True)
        if result.returncode:
            sys.exit(f"{check.name} failed with exit code {result.returncode}.")

    navigation = here / "check_navigation.py"
    report(navigation, run(navigation))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for check, result in zip(checks, pool.map(run, checks), strict=True):
            if result is not None:
                report(check, result)
    print(f"All {len(checks) + 1} checks passed.")


if __name__ == "__main__":
    main()
