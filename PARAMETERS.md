# Inputs needed to reproduce Figures 2–4

Source: Mansour & Hara, [AIAA 2021-3412](https://doi.org/10.2514/6.2021-3412), §§II–III, pp. 2–6. The C++ values below describe the independent reconstruction. The original simulation inputs remain unconfirmed.

## Physical inputs and boundaries

| What to recover | What the paper specifies | C++ reference choice | Why it matters |
|---|---|---|---|
| Box dimensions and aspect ratio | Four walls, square drawing, no physical scale | 8 × 8 mm, `--length-mm 8` | Sets the ion transit time and the size of the box relative to the Debye length and electron gyroradius. |
| Initial number densities | Uniform, quasineutral plasma | Both species at 2.8 × 10¹⁵ m⁻³, `--n0 2.8e15` | Sets the plasma frequency, Debye length and strength of charge separation. Figure 2 gives a later electron density, not the initial density. |
| Electrostatic condition on each wall and potential reference | Poisson equation and electric field definition | All four faces grounded at 0 V in `src/poisson.hpp` | The boundary condition affects the field. A common potential offset only changes the voltage reference. |
| Initial ion and electron bulk velocities | Zero bulk velocity for injected electrons, no explicit initial velocity vectors | Both species initially at rest, `Model` constructor in `src/model.hpp` | Can affect initial transients and rotation. |
| Kinetic wall flux implementation | Nonreflecting walls, kinetic fluxes by reference [15] | Outgoing moments of a drifting Maxwellian from the adjacent cell, no returning population, `wall()` in `src/model.hpp` | Determines particle, momentum and energy losses. Check [15] and any 2D-specific changes before assuming equivalence. |

The first four rows specify the initial and boundary value problem. For the fifth row, the conference paper cites Sahu, Mansour & Hara, *Full fluid moment model for low temperature magnetized plasmas*, Physics of Plasmas 27, 113505 (2020). The detailed flux formulas have not been verified against that source.

## Numerical details for matching the published evolution

| What to recover | C++ reference choice | Why it matters |
|---|---|---|
| Grid size, spacing and placement | Uniform cell-centered 64 × 64, 125 μm spacing, `--n 64`. Also tested 48 and 80 cells per side. | Governs sheath resolution and numerical diffusion. |
| Step size or adaptive rule | `--cfl 0.45`, acoustic and upper-hybrid bounds, steps shortened to output times | Affects resolution of fast electron oscillations and temporal damping. The 0.1 μs output interval is independent of the integration step. |
| MUSCL variables, slope limiter and wave speeds | Conservative reconstruction, generalized minmod with `--limiter 2`, global speed by species and direction | Can damp or alter the growth of azimuthal modes. |
| Poisson stencil, solver tolerance and electric-field evaluation | Five-point stencil, direct discrete sine transform, centered field differences. No iterative stopping tolerance. | The paper names HYPRE and MPI. Their precise configuration and field stencil are absent. |
| RK stage coupling and evaluation of electrical work | Recompute fields and recycled source at each stage. Evaluate electric work with cell momentum. | The continuum work term is known. Different discrete evaluations need not agree near walls. See the [work audit](METHOD.md#electrical-work-audit). |
| Any imposed perturbation, spectrum, amplitude or noise | Uniform primary runs, `--seed 0`. Separate neutral sinusoidal perturbation of amplitude 10⁻⁴. | Relevant to symmetry breaking. The paper does not say whether the instability was seeded deliberately. |
| Onset measurement and figure data | Quarter-turn residual and Fourier coefficients at radius 0.30 box widths, 0.1 μs sampling | Needed to compare quantitative onset times. The paper describes the changes visually. The [digitized maps](reference/README.md) are approximate. |

## Already specified

Argon ions are unmagnetized at 0.1 eV. Electrons start at 2 eV. The field is zero in Fig. 2 and 100 G into the page in Figs. 3 and 4. The electron energy equation evolves in Figs. 2 and 3. Figure 4 holds electrons at 2 eV. The model is collisionless with isotropic pressure and zero heat conduction. Uniform pair production balances integrated ion wall losses, with 3 eV of electron energy per pair. There is no independent ionization rate to fit. The paper specifies global Lax splitting, MUSCL and SSPRK3.

## What to prioritize

Recover the domain dimensions, initial density, wall conditions and mesh together. With physical inputs unchanged, the [10 μs baseline](example/mesh.csv) center potential changes from 6.38 to 5.42 V on refinement from 64 to 80 cells per side. For instability timing, obtain the perturbation procedure and a time series or onset criterion. At 7 μs the [perturbed calculation](example/perturbation.csv) reaches 2.55% quarter-turn mismatch while the uniform case is essentially symmetric. The estimate from Fig. 3 is 6.7%. Neither comparison uniquely identifies the missing inputs.
