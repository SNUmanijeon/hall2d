"""Typeset a research note from the verified full suite (default inputs only)."""
import argparse
import csv
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from analyze import INK, MUTED, REFERENCE

TEAL, RULE = "#007F76", "#CDDCDF"
plt.rcParams.update({"pdf.fonttype": 42, "font.family": "DejaVu Sans"})


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def page(number, label, title):
    fig = plt.figure(figsize=(8.5, 11))
    fig.text(.068, .948, f"HALL2D     /     {label.upper()}", color=TEAL,
             weight="bold", size=10)
    fig.text(.068, .895, title, weight="bold", color=INK, size=20)
    for y in [.93, .06]:
        fig.add_artist(plt.Line2D([.068, .932], [y, y], color=RULE, lw=.8))
    fig.text(.068, .033, "Mansour & Hara    /    AIAA 2021-3412    /    Independent numerical study",
             size=8.5, color=MUTED)
    fig.text(.93, .033, f"{number:02d}   /   06", ha="right", color=TEAL, weight="bold", size=9)
    return fig


def art(fig, path, bottom, height):
    ax = fig.add_axes([.04, bottom, .92, height])
    ax.imshow(plt.imread(path), interpolation="lanczos")
    ax.axis("off")


def note(fig, y, label, content, width=95):
    fig.text(.069, y, label, va="top", size=12, weight="bold", color=TEAL)
    fig.text(.069, y-.029, textwrap.fill(content, width), va="top",
             size=10.2, color=INK, linespacing=1.45)


def table(fig, y, widths, headers, rows):
    for i, values in enumerate([headers]+rows):
        yy = y-i*.029
        fig.add_artist(plt.Line2D([.068, .932], [yy-.01, yy-.01], color=RULE, lw=.65))
        for j, (x, cell) in enumerate(zip(widths, values)):
            fig.text(x, yy, cell, ha="right" if j else "left", color=INK if i else MUTED,
                     size=9.4, weight="normal" if i else "bold")


def save(pdf, fig):
    pdf.savefig(fig, dpi=205)
    plt.close(fig)


def report(root):
    data = {(r["case"], float(r["t_us"])): r for r in read(root/"diagnostics.csv")}
    ref = {(r["case"], float(r["t_us"])): r for r in read(REFERENCE/"panels.csv")
           if r["field"] == "ne"}
    mesh = read(root/"mesh.csv")
    seed = read(root/"perturbation.csv")
    checks = read(root/"checks.csv")
    work = {(Path(r["file"]).parent.name, float(r["t_us"])): r for r in read(root/"work.csv")}
    if len(data) != 403 or len(mesh) != 5 or len(seed) != 71 or len(checks) != 7:
        raise ValueError("Expected complete default study after verify.py")
    with PdfPages(root/"replication.pdf", metadata={"Title": "Hall2d | A two-fluid replication study"}) as pdf:
        fig = page(1, "Replication study", "A two-fluid model of a magnetized plasma")
        note(fig, .863, "The main result",
             "The calculation captures wall sheaths, clockwise electron flow and a fourfold density "
             "pattern. It misses the distinct times at which the published plasma cores lose symmetry. "
             "The comparison below uses the same color scale for both data sources.")
        art(fig, root/"density.png", .208, .548)
        note(fig, .186, "What the experiment represents",
             "The paper studies a square Penning-type discharge as a precursor to modeling Hall thrusters. "
             "Argon ions diffuse out through the walls. Each lost ion supplies a replacement ion and "
             "electron through a uniform source. No thruster channel or thrust calculation is included.")
        save(pdf, fig)

        fig = page(2, "Unmagnetized plasma", "Baseline at 10 μs")
        art(fig, root/"fig2.png", .602, .27)
        table(fig, .562, [.07, .484, .723, .926],
              ["Center value", "Paper band", "64 × 64", "80 × 80"],
              [[label, band, *[f"{float(r[key]):.3f}" for r in mesh[-2:]]]
               for label, key, band in [("Potential (V)", "phi_center", "4.75–5.00"),
                                      ("Density (10¹⁵ m⁻³)", "ne_center", "4.0–4.5"),
                                      ("Temperature (eV)", "Te_center", "1.2–1.3")]])
        a = [data["baseline", i/10] for i in range(90, 101)]
        p = [float(r["phi_center"]) for r in a]
        note(fig, .42, "How steady is the core?",
             f"The center potential ranges from {min(p):.3f} to {max(p):.3f} V in the final "
             "microsecond on the 64 × 64 grid. The density has a broad maximum around the center "
             "and falls near the walls. A small residual asymmetry remains in the solution.")
        difference = [float(work[k, 10]["difference"]) for k in ("baseline", "baseline80")]
        note(fig, .301, "The electrical work is sensitive to numerical transport",
             f"At 10 μs the work computed from cell velocities exceeds that implied by the actual "
             f"particle flux by {difference[0]:.2f} eV per recycled pair on the main grid and "
             f"{difference[1]:.2f} eV on the finer grid. The source supplies just 3 eV per pair. "
             "This discrepancy can bias the electron temperature and potential. The results are "
             "unsuitable for a quantitative energy balance.")
        note(fig, .15, "How to read the numbers",
             "The paper bands come from Fig. 2 colors. The simulated center averages four central "
             "cells. Both runs use the same inputs. Neither establishes mesh convergence.")
        save(pdf, fig)

        for idx, name in enumerate(("energy", "isothermal"), start=3):
            fixed = name == "isothermal"
            title = "Electrons held at 2 eV" if fixed else "Electrons with evolving temperature"
            fig = page(idx, "100 G into the page", title)
            art(fig, root/f"fig{idx}.png", .50 if fixed else .376, .371 if fixed else .495)
            y = .46 if fixed else .341
            vals = []
            for t in (1, 3, 7, 15):
                d, r = data[name, t], ref[name, t]
                vals.append([f"{t} μs", f"{float(d['phi_center']):.2f}",
                             f"{float(d['ne_center']):.2f}", f"{float(d['utheta_m_s'])*.001:.1f}",
                             f"{float(d['m4'])*100:.2f}", f"{float(r['m4'])*100:.2f}"])
            table(fig, y, [.07, .306, .448, .619, .769, .927],
                  ["Time", "φ₀ (V)", "nₑ*", "⟨uθ⟩ (km/s)", "m = 4 (%)", "Paper (%)"], vals)
            fig.text(.07, y-.151, "* Center density in 10¹⁵ m⁻³. Last two columns compare the same angular harmonic.",
                     size=8.5, color=MUTED)
            if fixed:
                control = data[name, 10]
                note(fig, .274, "The isothermal control",
                     f"At 10 μs the quarter-turn residual is {100*float(control['c4']):.1f}%. "
                     f"The m = 2 amplitude is {100*float(control['m2']):.2f}% and the dipole is "
                     f"{100*float(control['m1']):.2g}%. A twofold distortion can break quarter-turn "
                     "symmetry without translating the core. The paper reports distortion near 15 μs.")
                note(fig, .154, "Saturated density",
                     "Some published contours reach the darkest color. Their underlying maxima are "
                     "unknown. The scales above span the simulated range without clipping.")
            else:
                angles = [float(data[name, i/10]["m4_angle_deg"]) for i in range(10, 31)]
                turn = np.unwrap(angles, period=90)
                note(fig, .16, "Clockwise motion of the fourfold pattern",
                     f"The m = 4 crest moves from {turn[0]:+.0f}° to {turn[-1]:+.0f}° between 1 and "
                     "3 μs, unwrapping its angle every 0.1 μs. The mean flow is also clockwise. "
                     "Square walls favor m = 4, so the pattern alone does not identify an instability.")
            save(pdf, fig)

        fig = page(5, "Symmetry and rotation", "Does the core lose symmetry?")
        art(fig, root/"diagnostics.png", .45, .422)
        table(fig, .418, [.07, .36, .62, .92],
              ["Density residual", "Time", "Simulation (%)", "Paper estimate (%)"],
              [[label, f"{t} μs", f"{float(data[k,t]['c4'])*100:.3g}",
                f"{float(ref[k,t]['c4'])*100:.2f}"]
               for k, label in [("energy", "Energy"), ("isothermal", "Isothermal")]
               for t in (7, 15)])
        note(fig, .254, "What the residual measures",
             "Divide the root-mean-square difference between the density map and its 90° rotation "
             "by the RMS density. Image sampling gives a background of roughly 1% in early paper "
             "panels. The mode amplitudes use the magnitude of each Fourier coefficient divided by "
             "the mean on a circle of radius 0.30 times the box width.")
        note(fig, .14, "Perturbation check",
             f"A neutral sinusoidal density perturbation changed the residual from "
             f"{100*float(seed[0]['c4']):.3g}% initially to {100*float(seed[-1]['c4']):.3g}% at "
             "7 μs with evolving electron temperature. This run is separate from the uniform cases.")
        save(pdf, fig)

        fig = page(6, "Numerical evidence", "Resolution and assumptions")
        note(fig, .86, "Early grid sensitivity at 1 μs with evolving electron temperature",
             "The initial Debye length is 199 μm. The table holds the physical domain, density, "
             "magnetic field and CFL factor fixed. Time steps vary with the mesh and the solution.")
        table(fig, .75, [.07, .32, .511, .723, .925],
              ["Cells", "Δx (μm)", "Center φ (V)", "Center nₑ*", "Center Tₑ (eV)"],
              [[r["N"]+" × "+r["N"], f"{8000/int(r['N']):.1f}",
                *[f"{float(r[k]):.3f}" for k in ("phi_center", "ne_center", "Te_center")]]
               for r in mesh[:3]])
        fig.text(.07, .624, "* Density in 10¹⁵ m⁻³. The source figure gives no mesh or physical dimensions.",
                 size=8.5, color=MUTED)
        note(fig, .586, "Inputs and inferred choices",
             "The paper specifies Ar⁺ at 0.1 eV, electrons initially at 2 eV, and 0 or 100 G. "
             "We assumed a grounded 8 mm square, equal initial densities of 2.8 × 10¹⁵ m⁻³, "
             "zero initial flow, and outward half-Maxwellian fluxes from the boundary cells. "
             "These choices are plausible reconstructions. The paper does not fix all of them.")
        note(fig, .428, "Equations and discretization",
             "Both species retain inertia. Electron energy includes electrical work and 3 eV per "
             "injected electron. A cell-centered finite-volume scheme uses limited MUSCL slopes, "
             "global Lax–Friedrichs fluxes and three-stage SSP Runge–Kutta. A discrete sine "
             "transform solves Poisson’s equation at every stage. No collisions or heat conduction "
             "are included.")
        drift = max(float(r["max_ion_number_drift"]) for r in checks)
        residual = max(float(r["max_poisson_error_V"]) for r in checks)
        note(fig, .266, "Numerical checks",
             f"Across {sum(int(r['frames']) for r in checks)} saved frames in seven runs, the maximum "
             f"relative ion inventory change was {drift:.2g}. The largest absolute discrete Poisson "
             f"residual multiplied by Δx² was {residual:.2g} V. These checks test discrete consistency. "
             "They do not resolve the sensitivity to mesh and wall treatment.")
        note(fig, .143, "Source and comparison limits",
             "A. R. Mansour & K. Hara, AIAA 2021-3412, doi.org/10.2514/6.2021-3412. Color bands "
             "provide estimates only. Several density panels differ from the shared colorbar. "
             "Comparisons keep the published orientation and times without phase alignment.")
        save(pdf, fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    report(parser.parse_args().root)
