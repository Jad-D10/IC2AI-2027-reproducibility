"""Offline release verification. The original study commands never run here."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent


def run(folder, *args):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    print("\nChecking", folder, args[0], flush=True)
    subprocess.run([sys.executable, "-B", "-u", *args], cwd=ROOT/folder, env=env, check=True)


def main():
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=("rq1", "rq2", "both"), default="both")
    parser.add_argument("--quick", action="store_true", help="verify files and key values only")
    parser.add_argument("--prior", type=Path, help="also verify a pristine older checkout against both sets of hashes")
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=4)
    args = parser.parse_args()
    run(".", "check_integrity.py")
    run(".", "verification/check.py", *([] if args.prior is None else ["--prior", str(args.prior.resolve())]))
    run(".", "check_reported_values.py")
    run(".", "check_archived_comparisons.py")
    run("sensitivities", "calibration.py")
    if args.quick:
        print("PASS. Quick checks only. No resampling requested.")
        return
    with tempfile.TemporaryDirectory(prefix="archive-verification-") as temp:
        run(".", "replay/restore.py", str(Path(temp)/"restored"))
    if args.study in ("rq1", "both"):
        run("sensitivities/rq1", "replay.py")
    if args.study in ("rq2", "both"):
        run("sensitivities/rq2", "replay.py", "--workers", str(args.workers))
    print("PASS. Requested archived comparisons verified without simulation or refitting.")


if __name__ == "__main__":
    main()
