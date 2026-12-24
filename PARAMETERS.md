# Inputs needed to reproduce Figures 2–4

The target is the collisionless 2D argon box in [Mansour & Hara (2021)](https://doi.org/10.2514/6.2021-3412), §§II–III, pp. 2–6. Their §II explicitly cites [Sahu, Mansour & Hara (2020), Ref. 15](https://doi.org/10.1063/5.0021474) for kinetic wall fluxes. Ref. 15 tests a **1D axial xenon SPT-100** with two bulk velocity components, a 50 mm domain and a 300 V applied voltage. Its numerical methods provide useful leads. Its physical inputs do not identify the argon box.

## Closest 2D evidence for the missing inputs

[Mansour & Hara (2022), *Full fluid moment modeling of rotating spokes in Penning-type configuration*](https://doi.org/10.1088/1361-6595/ac6a73), PSST 31, 055012, cites the 2021 conference paper as **reference [28]**. Sections 2.2 and 4.2 explicitly associate that earlier work with a **uniform ionization source**. The journal article gives a detailed 2D baseline. It does not say every input was identical in 2021. Page numbers below are the printed article pages.

| Input | C++ reference v1 | Published 2022 baseline | Use for the simple 2021 case |
|---|---|---|---|
| Geometry | 8 × 8 mm | 10 × 10 mm square (§2.4, p. 4) | Best candidate size. Section 5.2 finds different early modes at 5, 10 and 20 mm. |
| Initial densities | 2.8 × 10¹⁵ m⁻³ each | 2.763 × 10¹⁵ m⁻³ each (§2.4) | Best candidate density. Initial plasma uniform and quasineutral (§4, Fig. 3). |
| Mesh | 64 × 64, 125 μm | 100 × 100, 100 μm in both directions, uniform cell centers (§2.4) | Prefer as the reconstruction target over the older 1D spacing. |
| Time step | Adaptive, CFL factor 0.45 | 1 ps, run through 20 μs (§2.4) | Benchmark step. Retain the 2021 output times, 10 μs for Fig. 2 and 1, 3, 7, 15 μs for Figs. 3–4. |
| Field and temperatures | 0 or 100 G into page, ions 0.1 eV, electrons initially 2 eV | 100 G into page, same temperatures (Fig. 1, §2.4) | Keep the zero-field baseline and the fixed 2 eV control from 2021 as well. |
| Walls | 0 V, absorbing | Grounded at 0 V, outgoing shifted-Maxwellian fluxes with no reflection or emission (§§2.2–2.3, Eq. 11) | Strong support for existing treatment. Exact boundary face reconstruction is unspecified. |
| Velocity and seed | Both species start at rest, injected at rest, no imposed seed in main runs | Both species **injected** at rest (§2.2), initially unperturbed plasma (§4) | Keep these choices. Initial bulk velocities and numerical noise are not quantified. |
| Source distribution | Uniform recycling | Ion loss redistributed in proportion to local electron density (§2.2, Eq. 6) | **Retain the 2021 uniform source.** The 2022 paper also reports similar spokes with uniform recycling (p. 6). |
| Reconstruction | Conserved variables, generalized minmod | Second-order MUSCL on primitive density, velocities and pressure with a harmonic limiter (§2.4, Van Leer [34]) | Strong 2D support for testing primitive reconstruction and van Leer limiting. Conserved variables still advance in time. |
| Flux and stepping | Global Lax–Friedrichs, SSPRK3 | Global Lax splitting, SSPRK3 (§2.4) | Same scheme families. |
| Poisson solver | Direct discrete sine transform | MPI/HYPRE, GMRES with multigrid preconditioning (§2.4) | The algebraic solver is documented. The electric-field stencil, convergence tolerance and discrete electrical work remain unclear. |

**Independent check.** At 2 eV and 2.763 × 10¹⁵ m⁻³, the initial Debye length is 0.200 mm. The journal mesh therefore has two cells per initial Debye length, as stated in §2.4. Our 8 mm reference has about 1.59. An 80 × 80 grid on 8 mm happens to have the same spacing as the journal mesh but changes the physical box size. Neither match guarantees sheath convergence.

**What changes in Eq. (6).** If the integrated ion loss per unit depth is $R_i$ and the box area is $A$, the 2021 source is $S=R_i/A$. The 2022 source is $S=R_i n_e/\int_A n_e\,dA$. They inject the same total number of pairs for the same ion loss. They agree for uniform density but redistribute particles and heating differently after sheaths form. The 2022 figures are useful comparisons, not exact replacement targets.

### Diagnostics that keep the five-moment equations intact

- The 2022 paper associates the early fourfold core with square geometry. It also resolves a peripheral mode near 12 and a loss of coherent fourfold structure around 6–7 μs (§4.1). Compare core and edge separately. The 2021 target remains Figs. 2–4 in the original paper.
- Figure 5 and §4.3 track the density pattern by averaging over radii from 0.5 to 4.0 mm in the 10 mm box. For an 8 mm box the same fractional range is 0.4–3.2 mm. The slopes of streaks in angle versus time measure pattern rotation. The reported 100–150 kHz across a range of fields is distinct from the mean electron velocity in our diagnostics.
- [Hara, Mansour & Tsikata (2022)](https://doi.org/10.1017/S002237782200068X), §3, Fig. 3 and §6, give a possible instability branch with opposing drifts and a sufficiently strong diamagnetic drift. This helps interpret clockwise propagation in the box. Rotation alone cannot establish the mechanism or the modified Simon–Hoh interpretation proposed in 2021.
- [Kuldinow, Mansour & Hara (2022)](https://doi.org/10.2514/6.2022-1564), §III.D, Fig. 4, suggest a useful verification experiment. With spatial transport, collisions and injection disabled and uniform crossed fields, scalar pressure should remain constant as bulk velocity changes. This isolates temporal source integration from the separate [transport and electrical work discrepancy](METHOD.md#electrical-work-audit).
- The [2023 axisymmetric abstract](https://doi.org/10.1109/ICOPS45740.2023.10481485) treats an RF reference cell in cylindrical coordinates. [Kuldinow et al. (2024)](https://doi.org/10.1016/j.jcp.2024.113030) develop a heat-flux closure for ten-moment gas dynamics. Neither supplies missing settings for the 2021 Cartesian plasma box.

## What Ref. 15 establishes for the earlier 1D model

| Item | Evidence in Sahu et al. (article page suffix) | Implication for the 2D reconstruction |
|---|---|---|
| Particle, momentum and energy fluxes | §II.D, pp. 4–5, Fig. 2 and Eqs. (17)–(22) integrate a shifted Maxwellian over each velocity half-space. | **Directly cited method.** The outgoing integrals agree with `wall()` in local wall coordinates. The exact 2D face states and any incoming population remain unconfirmed. |
| Energy closure | §II.A, p. 2 and §II.D, p. 5. Eq. (22) is total energy with γ = 5/3. Eq. (23) concerns internal energy. | The 2021 energy equation corresponds to the total-energy formulation. The C++ choice of γ = 5/3 is supported. The 2020 temperature solver evolves temperature, unlike the 2021 fixed-temperature control. |
| MUSCL reconstruction | §II.B, p. 3 uses primitive variables (density, velocity and pressure) and the van Leer harmonic limiter. | **Strong candidates for testing.** The 2021 paper specifies conservative updates, which are compatible with primitive reconstruction. It does not state the reconstruction variables or slope limiter. C++ uses conserved variables and generalized minmod. |
| Dissipation speed | Appendix, p. 10, Eqs. (A1)–(A4) and following text. The global maximum absolute characteristic speed reduces to max(absolute normal speed + sound speed). | Supports the global Lax–Friedrichs speed in C++. The 2D direction and species handling are implementation choices. |
| Cell spacing | §III, p. 6 reports 62.5 μm for the 1D fluid runs, approximately one steady-state Debye length. | **Resolution clue only.** The earlier suggestion of 128 × 128 cells on 8 mm followed this 1D spacing. Use the 2D paper above for the first comparison. |
| Explicit step | §III, p. 6 reports 4 ps ≈ 0.2 / ωₚₑ,max for the 1D total-energy solver (FFM-E). The 25 ps value belongs to FFM-T and NDD. | **Time-scale clue only.** The ratio is an observed setting, not a reported 2D CFL number. Re-evaluate it using the 2D electron density and keep the fluid and magnetic stability limits. |
| Initial and electrical conditions | §III, pp. 5–6 specifies anode/cathode potentials of 300/0 V and initializes FFM from the steady quasineutral drift-diffusion solution. | Does not supply the four wall potentials, uniform initial density, initial velocities, dimensions or perturbations of the 2021 box. |

**Wall flux check.** Rotate each wall into a local frame with positive velocity pointing outward. For zero out-of-plane drift, the positive branch of Eq. (17) gives the [half-space moments](METHOD.md#wall-moments-and-source) implemented in C++. Eqs. (20)–(21) print reduced tangential velocities. In dimensional variables the defining integral gives tangential number-momentum flux equal to number flux times the **dimensional** tangential velocity. The C++ routine uses consistent velocity units. Its [quadrature test](tests/test_model.cpp) checks all four fluxes with nonzero tangential velocity and both signs of normal drift. The 2021 model's zero-heat-conduction assumption still applies.

**Earlier 1D scaling estimate, superseded for this 2D comparison by the documented 1 ps step.** With the [saved 64 × 64 energy run](example/diagnostics.csv), the largest sampled electron density is 7.625 × 10¹⁵ m⁻³. Substitution in $0.2/\omega_{pe}=0.2\sqrt{m_e\epsilon_0/(n_e e^2)}$ gives about 41 ps. That is a scale estimate from our sampled data, not the authors' 2D step or a stability guarantee.

## Physical inputs and boundaries in the original 2021 paper

| What to recover | What the paper specifies | C++ reference choice | Why it matters |
|---|---|---|---|
| Box dimensions and aspect ratio | Four walls, square drawing, no physical scale | 8 × 8 mm, `--length-mm 8` | Sets the ion transit time and the size of the box relative to the Debye length and electron gyroradius. |
| Initial number densities | Uniform, quasineutral plasma | Both species at 2.8 × 10¹⁵ m⁻³, `--n0 2.8e15` | Sets the plasma frequency, Debye length and strength of charge separation. Figure 2 gives a later electron density, not the initial density. |
| Electrostatic condition on each wall and potential reference | Poisson equation and electric field definition | All four faces grounded at 0 V in `src/poisson.hpp` | The boundary condition affects the field. A common potential offset only changes the voltage reference. |
| Initial ion and electron bulk velocities | Zero bulk velocity for injected electrons, no explicit initial velocity vectors | Both species initially at rest, `Model` constructor in `src/model.hpp` | Can affect initial transients and rotation. |
| Kinetic wall flux implementation | Nonreflecting walls, kinetic fluxes by reference [15] | Outgoing moments of a drifting Maxwellian from the adjacent cell, no returning population, `wall()` in `src/model.hpp` | Ref. 15 supports the integral. The 2022 paper confirms no return flux for its box. The exact boundary state reconstruction is still unknown. |

## Numerical details omitted in 2021 and choices in C++ v1

| What to recover | C++ reference choice | Why it matters |
|---|---|---|
| Grid size, spacing and placement | Uniform cell-centered 64 × 64, 125 μm spacing, `--n 64`. Also tested 48 and 80 cells per side. | Governs sheath resolution and numerical diffusion. |
| Step size or adaptive rule | `--cfl 0.45`, acoustic and upper-hybrid bounds, steps shortened to output times | Affects resolution of fast electron oscillations and temporal damping. The 0.1 μs output interval is independent of the integration step. |
| MUSCL variables, slope limiter and wave speeds | Conservative reconstruction, generalized minmod with `--limiter 2`, global speed by species and direction | Can damp or alter the growth of azimuthal modes. |
| Poisson stencil, solver tolerance and electric-field evaluation | Five-point stencil, direct discrete sine transform, centered field differences. No iterative stopping tolerance. | The 2021 paper names HYPRE and MPI. The 2022 paper adds the iterative solver and preconditioner. |
| RK stage coupling and evaluation of electrical work | Recompute fields and recycled source at each stage. Evaluate electric work with cell momentum. | The continuum work term is known. Different discrete evaluations need not agree near walls. See the [work audit](METHOD.md#electrical-work-audit). |
| Any imposed perturbation, spectrum, amplitude or noise | Uniform primary runs, `--seed 0`. Separate neutral sinusoidal perturbation of amplitude 10⁻⁴. | Relevant to symmetry breaking. The paper does not say whether the instability was seeded deliberately. |
| Onset measurement and figure data | Quarter-turn residual and Fourier coefficients at radius 0.30 box widths, 0.1 μs sampling | Needed to compare quantitative onset times. The paper describes the changes visually. The [digitized maps](reference/README.md) are approximate. |

## Already specified in 2021

Argon ions are unmagnetized at 0.1 eV. Electrons start at 2 eV. The field is zero in Fig. 2 and 100 G into the page in Figs. 3 and 4. The electron energy equation evolves in Figs. 2 and 3. Figure 4 holds electrons at 2 eV. The model is collisionless with isotropic pressure and zero heat conduction. Uniform pair production balances integrated ion wall losses, with 3 eV of electron energy per pair. There is no independent ionization rate to fit. The paper specifies global Lax splitting, MUSCL and SSPRK3.

## What to prioritize

Keep C++ v1 as the control. For the next 2021 reconstruction use the 2022 size, density and mesh as a labeled hypothesis, with the original uniform source. The published 1 ps step would take 15 million steps to reach 15 μs. It is a reference for temporal convergence, not a confirmed requirement of the 2021 run. With physical inputs unchanged, the [10 μs baseline](example/mesh.csv) center potential changes from 6.38 to 5.42 V on refinement from 64 to 80 cells per side. For a numerical sensitivity test, compare primitive and conservative reconstruction and the van Leer and generalized minmod limiters independently, holding the physical inputs fixed. Recheck the [electrical work discrepancy](METHOD.md#electrical-work-audit) with each choice. For instability timing, obtain the perturbation procedure and a time series or onset criterion. At 7 μs the [perturbed calculation](example/perturbation.csv) reaches 2.55% quarter-turn mismatch while the uniform case is essentially symmetric. The estimate from Fig. 3 is 6.7%. Neither comparison uniquely identifies the missing inputs.
