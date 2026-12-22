"""Run the repository checks in separate interpreters and stop on failure."""
from pathlib import Path
import subprocess
import sys


def main():
    if not __debug__:
        sys.exit("Checks need assertions. Unset PYTHONOPTIMIZE and run without -O.")
    here = Path(__file__).resolve().parent
    checks = sorted(here.glob("verify_*.py"))
    if not checks:
        sys.exit("No numerical checks found.")
    checks.append(here / "check_navigation.py")
    for check in checks:
        print(f"Running {check.name}", flush=True)
        result = subprocess.run([sys.executable, str(check)], cwd=here.parent)
        if result.returncode:
            sys.exit(f"{check.name} failed with exit code {result.returncode}.")
    print(f"All {len(checks)} checks passed.")


if __name__ == "__main__":
    main()
