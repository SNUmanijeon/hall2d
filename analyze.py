"""Plot snapshots and compare them to digitized estimates for AIAA 2021-3412.

Run with `python analyze.py results`. Units are SI, except t_us, B_G, Te (eV),
and ne in summary files (10^15 m^-3). Arrays have y increasing up the page.
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
from scipy.ndimage import map_coordinates


# The directory name selects the reference, *not* the field or grid used for plotting.
CASES = {
    "baseline": (2, "Without magnetization", "#546482"),
    "energy": (3, "Electron energy equation", "#007F76"),
    "isothermal": (4, "Isothermal electrons", "#BC5018"),
}
FIELDS = {
    "phi": ("Potential", r"$\phi$ (V)"),
    "ne": ("Electron density", r"$n_e$ ($10^{15}$ m$^{-3}$)"),
    "Te": ("Electron temperature", r"$T_e$ (eV)"),
}
REFERENCE = Path(__file__).resolve().parent / "reference"
INK, MUTED = "#122642", "#475972"


def read_state(path):
    with path.open() as f:
        meta = dict(word.split("=") for word in next(f).strip("# \n").split())
        t, b = float(meta["t_us"]), float(meta["B_G"])
        cols = next(f).strip().split(",")
        raw = np.loadtxt(f, delimiter=",")
    n = int(np.sqrt(len(raw)))
    if n < 3 or raw.shape != (n*n, len(cols)) or not np.isfinite(raw).all():
        raise ValueError(f"Invalid square snapshot: {path}")
    a = dict(zip(cols, raw.T.reshape(-1, n, n)))
    x, y = a["x_m"], a["y_m"]
    dx = x[0, 1] - x[0, 0]
    if dx <= 0 or not all(np.allclose(coord, coord[0, 0] + index*dx)
                          for coord, index in zip((y, x), np.indices(x.shape))):
        raise ValueError(f"Expected a uniform mesh with x increasing first: {path}")
    a["ne"] *= 1e-15
    return t, b, n*dx, a


def center(z):
    """Bilinear value at the box center on odd and even cell-centered grids."""
    n = len(z)
    return z[(n-1)//2:n//2+1, (n-1)//2:n//2+1].mean()


def modes(ne):
    """Relative C4 residual and angular Fourier modes at radius 0.3 L.

    Maximum of harmonic m, in degrees CCW from +x, modulo 360/m. Pattern
    angles can alias in time and are unreliable for small amplitudes.
    """
    n = len(ne)
    theta = np.arange(256) * (2*np.pi/256)
    coords = (n-1)/2 + 0.3*n * np.array([np.sin(theta), np.cos(theta)])
    ring = map_coordinates(ne, coords, order=1, mode="nearest")
    spec = np.fft.rfft(ring) / ring.sum()
    c4 = np.sqrt(np.mean((ne - np.rot90(ne))**2) / np.mean(ne**2))
    result = dict(c4=c4)
    for m in (1, 2, 4):
        amplitude = abs(spec[m])
        result[f"m{m}"] = amplitude
        angle = -np.angle(spec[m], deg=True)/m
        result[f"m{m}_angle_deg"] = angle if amplitude > 1e-12 else None
    return result


def diagnostics(case, t, b, length, a):
    ne = a["ne"]
    w = ne / ne.sum()
    x = a["x_m"] - a["x_m"].mean()
    y = a["y_m"] - a["y_m"].mean()
    r = np.hypot(x, y)
    # The center of an odd grid has undefined azimuth. Exclude it from both sums.
    mask = r > 1e-10*length
    vtheta = (x*a["ve"] - y*a["ue"])[mask] / r[mask]
    row = dict(case=case, t_us=t, B_G=b, L_m=length, N=len(ne),
               centroid_x_m=np.sum(w*x), centroid_y_m=np.sum(w*y),
               utheta_m_s=np.average(vtheta, weights=w[mask]), **modes(ne))
    for k in FIELDS:
        z = a[k]
        row.update({f"{k}_center": center(z), f"{k}_mean": z.mean(),
                    f"{k}_min": z.min(), f"{k}_peak": z.max()})
    return row


def compare(diag, field, sim, ref, image):
    """No spatial or phase alignment. Compare on the reference's unit square."""
    k = (np.arange(len(image)) + 0.5) * len(sim) / len(image) - 0.5
    sampled = map_coordinates(sim, np.meshgrid(k, k, indexing="ij"), order=1, mode="nearest")
    lo, hi, step = (float(ref[key]) for key in ("lo", "hi", "step"))
    # Estimate the field observable with the paper's binned, saturating color scale.
    display = np.clip(lo + step*(0.5 + np.floor((sampled-lo)/step)), lo, hi)
    out = dict(case=diag["case"], t_us=diag["t_us"], field=field,
               paper_lo=lo, paper_hi=hi, paper_step=step)
    for key in ("center", "mean", "peak"):
        out["sim_"+key] = diag[field+"_"+key]
        out["paper_"+key] = float(ref[key])
    out["raw_rmse"] = np.sqrt(np.mean((sampled-image)**2))
    out["display_rmse"] = np.sqrt(np.mean((display-image)**2))
    return out


def heading(fig, title, subtitle):
    h = fig.get_figheight()
    fig.text(.035, 1-.18/h, title, va="top", size=16, weight="bold", color=INK)
    fig.text(.035, 1-.50/h, subtitle, va="top", size=10, color=MUTED)


def panels(root, case, shots, b, length):
    """Preserve native cell values. A single color scale spans all times per field."""
    num, name, _ = CASES[case]
    fields = list(FIELDS)[:2 if case == "isothermal" else 3]
    baseline = case == "baseline"
    nc, nr = (3, 1) if baseline else (len(shots), len(fields))
    n = len(next(iter(shots.values()))["ne"])
    side = 2.72 if baseline else 2.20
    left, gap = (.38, .95) if baseline else (1.35, .12)
    w, h = left + nc*side + (nc-1)*gap + .93, 1.38 + nr*side + (nr-1)*gap
    fig = plt.figure(figsize=(w, h))
    desc = f"$B_z$ = {b:g} G    ·    {n} × {n} cells    ·    {length*1e3:g} mm square    ·    +x right, +y up"
    if baseline:
        desc += f"    ·    {next(iter(shots)):g} μs"
    heading(fig, f"{name}   /   Simulation for Fig. {num}", desc)

    for j, field in enumerate(fields):
        values = [a[field] for a in shots.values()]
        vmin, vmax = min(z.min() for z in values), max(z.max() for z in values)
        if np.isclose(vmin, vmax):
            eps = .01*max(abs(vmin), 1.)
            vmin, vmax = vmin-eps, vmax+eps
        label, unit = FIELDS[field]
        y = h-1.08-side - (0 if baseline else j*(side+gap))
        for i, (t, a) in enumerate(shots.items()):
            x = left + (j if baseline else i)*(side+gap)
            ax = fig.add_axes([x/w, y/h, side/w, side/h])
            im = ax.imshow(a[field], origin="lower", cmap="OrRd", interpolation="nearest",
                           vmin=vmin, vmax=vmax)
            ax.set(xticks=[], yticks=[])
            if baseline or j == 0:
                title = f"{label}, {unit}" if baseline else f"{t:g} μs"
                ax.set_title(title, color=INK, weight="semibold", fontsize=11)
            if not baseline and i == 0:
                ax.set_ylabel(label.replace(" ", "\n") + "\n" + unit, rotation=0,
                              ha="right", va="center", labelpad=9, fontsize=10, color=INK)
        cax = fig.add_axes([(x+side+.09)/w, (y+.07)/h, .115/w, (side-.14)/h])
        fig.colorbar(im, cax=cax, ticks=MaxNLocator(5))
        cax.tick_params(length=2, labelsize=9)
    fig.savefig(root/f"fig{num}.png", dpi=180, bbox_inches="tight", pad_inches=.23)
    plt.close(fig)


def series(root, rows, reference, centers):
    if centers:
        charts = [(k+"_center", f"{title}, {unit}", 1.) for k, (title, unit) in FIELDS.items()]
        name, title = "comparison", "At the center of the box"
        note = "Triangles mark saturation limits. Density colors in Figs. 3–4 only approximately match the published scale."
    else:
        charts = [("m1", "Dipole amplitude, m = 1 (%)", 100.),
                  ("m4", "Fourfold amplitude, m = 4 (%)", 100.),
                  ("c4", "Quarter-turn residual (%)", 100.),
                  ("utheta_m_s", "Mean azimuthal velocity (km/s)", .001)]
        name, title = "diagnostics", "Electron density and rotation"
        note = "Modes at r = 0.3 L. Negative electron velocity indicates clockwise flow."
    fig, axes = plt.subplots(1 if centers else 2, 3 if centers else 2,
                             figsize=(11.8, 4.45 if centers else 7.25))
    heading(fig, title, note)
    fig.subplots_adjust(left=.075, right=.975, top=1-1.54/fig.get_figheight(),
                        bottom=.6/fig.get_figheight(), hspace=.55, wspace=.25)
    handles = []
    for case, (num, _, color) in CASES.items():
        data = [d for d in rows if d["case"] == case]
        if not data:
            continue
        label = {"baseline": "Baseline", "energy": "Energy", "isothermal": "Isothermal"}[case]
        handles.append(Line2D([], [], color=color, lw=2, label=f"{label} (Fig. {num})"))
        times = [d["t_us"] for d in data]
        for ax, (key, _, scale) in zip(axes.flat, charts):
            ax.plot(times, [d[key]*scale for d in data], color=color, lw=1.45,
                    marker="." if len(data) == 1 else None)
            field = key.split("_")[0] if centers else "ne"
            for (c, t, f), ref in reference.items():
                if c == case and times[0] <= t <= times[-1] and f == field and key != "utheta_m_s":
                    value = float(ref["center" if centers else key])
                    shape = "o"
                    if centers:
                        if value >= float(ref["hi"]):
                            shape = "^"
                        elif value <= float(ref["lo"]):
                            shape = "v"
                    ax.scatter(t, value*scale, marker=shape, s=80 if case == "energy" else 30,
                               facecolors="white", edgecolors=color, lw=1.5, zorder=4)
    handles.append(Line2D([], [], color=MUTED, marker="o", mfc="white", linestyle="none",
                          label="Digitized paper"))
    fig.legend(handles=handles, frameon=False, loc="upper left", ncol=4,
               bbox_to_anchor=(.026, 1-.72/fig.get_figheight()), fontsize=10)
    for ax, (key, label, _) in zip(axes.flat, charts):
        ax.set_title(label, loc="left", weight="semibold", color=INK, fontsize=11)
        ax.set_xlabel("Time (μs)", color=MUTED)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#DBE3EA", lw=.7)
        ax.tick_params(labelsize=9, colors=MUTED)
        ax.xaxis.set_major_locator(MaxNLocator(6))
        if key == "utheta_m_s":
            ax.axhline(0, color=MUTED, lw=.8, ls="--")
        elif not centers:
            ax.set_ylim(bottom=-.04*ax.get_ylim()[1])
    fig.savefig(root/f"{name}.png", dpi=180)
    plt.close(fig)


def density_montage(root, pairs):
    """Compare shapes directly at fixed orientation and fixed color limits."""
    fig = plt.figure(figsize=(11.85, 9.35))
    heading(fig, "Electron density across the box",
            "Paper estimates and native solver cells use the same scale. Each square spans the full box.")
    for case, (num, label, _) in CASES.items():
        times = (10,) if case == "baseline" else (1, 3, 7, 15)
        x0 = .112 if case == "baseline" else .309
        y0 = .84 if case != "isothermal" else .345
        title = "Baseline" if case == "baseline" else label
        fig.text(x0, y0+.044, f"Fig. {num}   /   {title}", color=INK, size=11, weight="bold")
        for i, t in enumerate(times):
            x = x0 + .17*i
            fig.text(x+.081, y0+.01, f"{t} μs", ha="center", color=MUTED, size=10)
            for j, (z, source) in enumerate(zip(pairs[case, t], ("Digitized", "Simulation"))):
                ax = fig.add_axes([x, y0-.195-.202*j, .16, .195])
                image = ax.imshow(z, origin="lower", interpolation="nearest",
                                  cmap="OrRd", vmin=0, vmax=4.5)
                ax.set(xticks=[], yticks=[])
                if i == 0 and case != "energy":
                    ax.set_ylabel(source, rotation=0, ha="right", va="center",
                                  color=INK, labelpad=9, fontsize=10)
    cax = fig.add_axes([.05, .25, .145, .018])
    fig.colorbar(image, cax=cax, orientation="horizontal", ticks=[0, 1.5, 3, 4.5], extend="max")
    fig.text(.05, .295, FIELDS["ne"][1], color=INK, size=11, weight="bold")
    fig.text(.05, .168, "Colors saturate above\n4.5 on this scale.\n\nThe density palette\nin Figs. 3–4 differs\nfrom the printed\ncolor bar.",
             color=MUTED, va="top", size=10, linespacing=1.35)
    fig.savefig(root/"density.png", dpi=180, bbox_inches="tight", pad_inches=.23)
    plt.close(fig)


def save_csv(path, records):
    if not records:
        return
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def analyze(root):
    with (REFERENCE/"panels.csv").open() as f:
        ref = {(r["case"], float(r["t_us"]), r["field"]): r for r in csv.DictReader(f)}
    rows, comparisons, pairs = [], [], {}
    with np.load(REFERENCE/"maps.npz") as maps:
        for case in CASES:
            files = sorted((root/case).glob("state_*.csv"), key=lambda p: int(p.stem[6:]))
            if not files:
                continue
            shots = {}
            previous, grid = -np.inf, None
            targets = (10.,) if case == "baseline" else (1., 3., 7., 15.)
            for path in files:
                t, b, length, a = read_state(path)
                if t <= previous or (grid and (b, length, len(a["ne"])) != grid):
                    raise ValueError(f"Mixed snapshots or non-increasing times at {path}")
                previous, grid = t, (b, length, len(a["ne"]))
                row = diagnostics(case, t, b, length, a)
                rows.append(row)
                if t in targets:
                    shots[t] = a
                    for k in FIELDS:
                        if (case, t, k) in ref:
                            image = maps[f"{case}_{int(t)}_{k}"]
                            comparisons.append(compare(row, k, a[k], ref[case, t, k], image))
                            if k == "ne":
                                pairs[case, t] = image, a[k]
            if len(shots) != len(targets):
                print(f"{case}: missing reference times {sorted(set(targets)-shots.keys())} μs")
            panels(root, case, shots or {t: a}, b, length)
    if not rows:
        raise SystemExit(f"No state_*.csv snapshots in {root}/{{baseline,energy,isothermal}}")
    save_csv(root/"diagnostics.csv", rows)
    save_csv(root/"comparison.csv", comparisons)
    if len(pairs) == 9:
        density_montage(root, pairs)
    series(root, rows, ref, centers=False)
    series(root, rows, ref, centers=True)
    print(f"Analyzed {len(rows)} snapshots and compared {len(comparisons)} paper panels.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path("results"))
    analyze(parser.parse_args().root)
