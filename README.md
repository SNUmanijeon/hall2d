# hall2d

A small, non-neutral two-fluid plasma simulator and an **independent partial replication** of Mansour & Hara, [*Development of 2D Full-Fluid Moment Model for Partially Magnetized Low-Temperature Plasmas*](https://doi.org/10.2514/6.2021-3412), AIAA 2021-3412, Figs. 2–4.

This is the paper's square Penning-type test problem. It isolates cross-field transport and rotating structures relevant to Hall thrusters. It has no discharge channel, applied axial voltage, cathode, or neutral gas kinetics. It cannot predict thrust.

[Read the six-page study](example/replication.pdf) · [Panel comparisons](example/comparison.csv) · [Digitization and uncertainty](reference/README.md) · [Numerical method](METHOD.md) · [Research papers](References/)

![Comparison of simulated and digitized electron density](example/density.png)

## Run it

Use Linux, a C++17 compiler (tested with GCC 14), Make, double-precision FFTW 3, and Python 3.10+ with the dependencies in `requirements.txt`. On Debian the development package for FFTW is `libfftw3-dev`. The Makefile also supports Debian runtime-only images with `libfftw3.so.3`. Run these commands from the repository root. The current cloud machine already has the dependencies.

```sh
# If needed in a new Python environment
python -m pip install -r requirements.txt

make
make test
build/hall2d --help

# Three short runs through 10 ns, including output and plotting
python replicate.py --smoke -j 3 results/quick

# Run a single magnetized case to 1 microsecond
build/hall2d --B-G -100 --end-us 1 --out results/single/energy
python analyze.py results/single
```

Output directories for new runs must be fresh. The short examples intentionally lack the later comparison times. For a full reproduction of the study, including mesh and perturbation tests, use the following commands.

```sh
python replicate.py -j 4 results/new
python report.py results/new
python explore.py results/new
```

Use `--main-only` for just the three primary cases. This still produces plots and comparisons, but the PDF requires the full suite. Each process uses one core. Budget tens of minutes and roughly 400 MB of disk space for a full run on a small four-core cloud machine. Decrease `-j` on smaller machines. The solver is explicit and uses the physical mass ratio. Even at 64 × 64, 15 μs can require hundreds of thousands of steps. To regenerate the plots, checks, report and offline HTML from the full set of CSVs, run `make study ROOT=results/new`.

## What the code reproduces

| Paper | Run | Electron closure | Signed field | Comparison times (μs) |
|---|---|---|---:|---|
| Fig. 2 | baseline | Total energy | 0 G | 10 |
| Fig. 3 | energy | Total energy | −100 G | 1, 3, 7, 15 |
| Fig. 4 | isothermal | Fixed 2 eV | −100 G | 1, 3, 7, 15 |

The simulated unmagnetized plasma develops a central density maximum and electron-depleted wall layers. On the 64 × 64 grid the center potential at 10 μs is 6.38 V, above the digitized 4.75–5 V band. The 80 × 80 calculation gives about 5.42 V. The potential is **grid sensitive**. The paper omits the physical side length and initial density. We used 8 mm and 2.8 × 10¹⁵ m⁻³, with grounded walls. These are estimates.

Both magnetized runs exhibit clockwise electron circulation and a pronounced fourfold density pattern. At 3 μs the evolving-temperature run gives an m = 4 amplitude of 9.1% on a ring at 0.30 box widths, compared with roughly 6.8% digitized. The isothermal values are 6.0% and 5.5%. The early m = 4 phase also moves clockwise.

**The reported instability ordering was not reproduced.** At 7 μs the uniform energy run is still fourfold symmetric to numerical precision. The paper shows about 6.7% quarter-turn mismatch. Adding a 0.01% charge-neutral density perturbation gives 2.55% mismatch at 7 μs. In the isothermal run the mismatch reaches 15.7% by 10 μs and the m = 2 component is much larger than the dipole. The paper describes symmetry loss near 15 μs. The onset can depend on seed amplitude, mesh, wall fluxes and numerical dissipation. This calculation cannot establish a modified Simon–Hoh instability.

**There is a significant energy consistency error.** At 10 μs on the main baseline grid the cell-centered electric work and the work implied by numerical electron transport differ by 4.28 eV per recycled pair. This exceeds the 3 eV source energy. Ion recycling and the discrete Poisson equation pass independent checks, but absolute voltages, temperatures and instability growth rates need further numerical study. See [the audit](METHOD.md#electrical-work-audit).

## Inspect and modify

* `src/model.hpp` contains the finite-volume equations, kinetic boundaries, source, limiter and time integrator. `src/poisson.hpp` solves for the potential. `src/hall2d.cpp` handles command-line parameters and snapshots.
* `--n` sets the cells per side, `--length-mm` the full side, `--n0` the initial number density in m⁻³, and `--B-G` the signed out-of-plane field. The ion temperature and injected electron temperature are constants in `model.hpp`. Use `--isothermal` to suppress electron energy evolution.
* `--seed` is a fractional amplitude for a deterministic, charge-neutral density perturbation. It defaults to zero. The separate perturbation study uses 0.0001. `--limiter` chooses a generalized minmod parameter from 1 to 2. `--cfl` controls the explicit step. `--every-us` is the output interval. The solver shortens steps to land on output times.
* `replicate.py` lists all seven experiments. The three directory names in the table select the references for `analyze.py` and `explore.py`. Give custom experiments their own parent directory. Neither the numerical code nor its initial conditions depend on the digitized arrays.
* `state_*.csv` files contain time (μs) and field (G) in the first comment, followed by a header and one row per cell, x increasing first from the lower left. Columns are x and y (m), ion and electron densities (m⁻³), potential (V), electron temperature (eV), then ion and electron velocities (m/s).
* `example/snapshots.npz` contains the nine simulated target snapshots. Load, for example, `numpy.load("example/snapshots.npz")["energy_7_ne"]` to obtain the 7 μs electron density in m⁻³, indexed [y, x]. The compact archive uses the CSV field names. In contrast, the analysis summary tables and reference maps express electron density in **10¹⁵ m⁻³**.
* `diagnostics.csv` contains center, mean and extremal values, centroid coordinates relative to the box center (m), modes, phase angles and mean azimuthal flow. `comparison.csv` covers all 23 paper panels, including raw RMS errors and errors after binning and clipping to approximate the printed colors. The digitized images only approximate the authors' fields. There is no phase alignment.
* `mesh.csv`, `perturbation.csv`, `checks.csv` and `work.csv` document the sensitivity experiments and consistency checks. The standalone `explorer.html` generated by `explore.py` (also included in the downloadable bundle under `example/`) shows every main-case output and the closest available paper panel. Download and open it locally in a JavaScript-enabled browser. Only the display data are quantized to 16 bits.

For follow-up work, first improve the coupling of electric work to the numerical particle flux and the sheath boundary treatment. Then repeat the spatial and time refinement studies with controlled perturbations before interpreting mode growth physically.
