"""Run the AIAA 2021-3412 examples and the numerical sensitivity checks."""
from concurrent.futures import ThreadPoolExecutor
import argparse
from pathlib import Path
import subprocess
import sys

# Every run starts from t=0. Field is signed in gauss, time is in microseconds.
# Longest runs go first so a small thread pool stays busy.
CASES = {
    "isothermal": (64, -100, 15, ["--isothermal"]),
    "energy": (64, -100, 15, []),
    "baseline80": (80, 0, 10, []),
    "baseline": (64, 0, 10, []),
    "perturbed": (64, -100, 7, ["--seed", "1e-4"]),
    "check80": (80, -100, 1, []),
    "check48": (48, -100, 1, []),
}
MAIN = ("energy", "isothermal", "baseline")


def run_case(root, name, smoke=False):
    n, field, end, extra = CASES[name]
    cmd = ["build/hall2d", "--n", str(n), "--length-mm", "8", "--n0", "2.8e15",
           "--limiter", "2", "--cfl", "0.45", "--B-G", str(field), *extra,
           "--end-us", "0.01" if smoke else str(end),
           "--every-us", "0.005" if smoke else "0.1", "--out", str(root/name)]
    print("Running", name, flush=True)
    with (root/f"{name}.log").open("x") as log:
        log.write(" ".join(cmd) + "\n")
        log.flush()
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    print("Finished", name, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="new output directory")
    parser.add_argument("-j", "--jobs", type=int, default=1, help="concurrent processes")
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--main-only", action="store_true", help="omit sensitivity studies")
    options.add_argument("--smoke", action="store_true", help="first 10 ns of each main run")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("jobs must be positive")
    subprocess.run(["make"], check=True)
    args.root.mkdir(parents=True, exist_ok=False)
    names = MAIN if args.smoke or args.main_only else CASES
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [pool.submit(run_case, args.root, name, args.smoke) for name in names]
        for task in tasks:
            task.result()
    subprocess.run([sys.executable, "analyze.py", args.root], check=True)
    if not args.main_only and not args.smoke:
        subprocess.run([sys.executable, "verify.py", args.root], check=True)


if __name__ == "__main__":
    main()
