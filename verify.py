"""Independent checks on the CSV output from the full replicate.py suite."""
import argparse
import csv
import subprocess
from pathlib import Path

import numpy as np

from analyze import diagnostics, read_state, save_csv
from replicate import CASES, MAIN

E, EPS0 = 1.602176634e-19, 8.8541878128e-12
TARGETS = {"baseline": (10,), "energy": (1, 3, 7, 15), "isothermal": (1, 3, 7, 15)}


def poisson_residual(a):
    """Maximum absolute difference in the discrete Poisson equation, in V."""
    phi, ni, ne = a["phi"], a["ni"], a["ne"]*1e15
    dx = a["x_m"][0, 1] - a["x_m"][0, 0]
    # Odd reflection across the four grounded wall faces.
    p = np.pad(phi, 1, mode="edge")
    p[[0, -1], :] *= -1
    p[:, [0, -1]] *= -1
    negative_laplacian = 4*phi-p[:-2, 1:-1]-p[2:, 1:-1]-p[1:-1, :-2]-p[1:-1, 2:]
    return np.max(np.abs(negative_laplacian - E*dx**2/EPS0*(ni-ne)))


def check_case(root, name, archive):
    n, b, end, options = CASES[name]
    rows = []
    charge_error, inventory_error = 0., 0.
    paths = sorted((root/name).glob("state_*.csv"))
    if len(paths) != 10*end+1:
        raise ValueError(f"Expected {10*end+1} snapshots in {root/name}, got {len(paths)}")
    for index, path in enumerate(paths):
        t, field, length, a = read_state(path)
        if t != index/10 or b != field or abs(length-.008) > 1e-12 or len(a["ne"]) != n:
            raise ValueError(f"Unexpected mesh, field or time at {path}")
        if min(a[k].min() for k in ("ni", "ne", "Te")) <= 0:
            raise ValueError(f"Lost positivity at {path}")
        if "--isothermal" in options and not np.all(a["Te"] == 2.):
            raise ValueError(f"Isothermal temperature changed at {path}")
        if index == 0:
            seed = 1.e-4 if "--seed" in options else 0.
            phase = 2*np.pi*((a["x_m"]+2*a["y_m"])/length-1.5)
            density = 2.8*(1+seed*np.sin(phase))
            for z in [a["ne"], a["ni"]*1e-15]:
                np.testing.assert_allclose(z, density, rtol=3e-12)
            if any(a[k].any() for k in ("ui", "vi", "ue", "ve", "phi")) or not np.all(a["Te"] == 2):
                raise ValueError(f"Bad initial condition at {path}")
        charge_error = max(charge_error, poisson_residual(a))
        inventory_error = max(inventory_error, abs(a["ni"].mean()/2.8e15-1))
        rows.append(diagnostics(name, t, b, length, a))
        if t in TARGETS.get(name, ()):
            for k, arr in a.items():
                # Restore SI densities for the compact snapshot archive.
                archive[f"{name}_{int(t)}_{k}"] = arr*1e15 if k == "ne" else arr
    if charge_error > 1e-8 or inventory_error > 1e-9:
        raise ValueError(f"{name}: residual {charge_error}, inventory drift {inventory_error}")
    check = dict(case=name, frames=len(rows), N=n, max_ion_number_drift=inventory_error,
                 max_poisson_error_V=charge_error, min_Te_eV=min(r["Te_min"] for r in rows),
                 min_ne_1e15=min(r["ne_min"] for r in rows))
    return rows, check


def verify(root):
    archive, data, checks = {}, {}, []
    for name in CASES:
        data[name], check = check_case(root, name, archive)
        checks.append(check)
        print(name, "passed", check["frames"], "frames")
    subprocess.run(["make", "build/work"], check=True)
    paths = [root/name/f"state_{i:04d}.csv"
             for name in ("baseline", "baseline80", "energy", "check48", "check80", "perturbed")
             for i in range(0, 10*CASES[name][2]+1, 10)]
    with (root/"work.csv").open("w") as out:
        subprocess.run(["build/work", *paths], stdout=out, check=True)
    save_csv(root/"checks.csv", checks)
    np.savez_compressed(root/"snapshots.npz", **archive)
    selected = [data[k][10] for k in ("check48", "energy", "check80")]
    selected.extend(data[k][-1] for k in ("baseline", "baseline80"))
    save_csv(root/"mesh.csv", selected)
    save_csv(root/"perturbation.csv", data["perturbed"])
    with (root/"comparison.csv").open() as f:
        compared = [(r["case"], float(r["t_us"]), r["field"]) for r in csv.DictReader(f)]
    expected = [(k, t, field) for k in MAIN for t in TARGETS[k]
                for field in (["phi", "ne"] if k == "isothermal" else ["phi", "ne", "Te"])]
    if sorted(compared) != sorted(expected):
        raise ValueError("Run analyze.py on the complete output to compare all 23 panels")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    verify(parser.parse_args().root)
