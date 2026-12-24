# Model and checks

## Problem definition

Mansour & Hara, [AIAA 2021-3412](https://doi.org/10.2514/6.2021-3412), sections II–III and Eqs. (1)–(12), describe a non-neutral electrostatic plasma between four absorbing walls. We take x to the right and y upward. The imposed field points into the page, so the signed component is −0.010 T for electrons. Ions have no magnetic force. We use singly charged argon with mass 39.948 u minus one electron mass, the physical electron mass, and vacuum permittivity.

We solve these SI equations with temperatures in eV and scalar pressures $p_s=e n_s T_s$.

$$
\partial_t n_s + \nabla\cdot(n_s\mathbf u_s)=S,
\qquad \nabla^2\phi=-e(n_i-n_e)/\epsilon_0,\qquad \mathbf E=-\nabla\phi .
$$

$$
\partial_t(n_s\mathbf u_s)+\nabla\cdot(n_s\mathbf u_s\mathbf u_s + p_s I/m_s)
=\frac{q_s n_s}{m_s}\left[\mathbf E+B_s(v_s,-u_s)\right].
$$

$$
U_e=\tfrac{1}{2}m_e n_e |\mathbf u_e|^2+\tfrac32 p_e,
\quad
\partial_t U_e+\nabla\cdot[(U_e+p_e)\mathbf u_e]
=-e n_e \mathbf u_e\cdot\mathbf E+\tfrac32 e T_0 S .
$$

Here $q_i=e$, $q_e=-e$, $T_i=0.1$ eV, $T_0=2$ eV, and $\gamma_e=5/3$ for the total energy closure. The isothermal case imposes $T_e=T_0$ and omits the energy equation. The pressure term in the number-momentum flux includes the mass denominator required by Eq. (2), even though the notation in Eqs. (7)–(8) drops it. The model neglects interspecies collisions, viscosity and conductive heat flux. A pair source brings in no bulk momentum. Integrating number momentum accounts for the dilution of the fluid velocity by stationary particles.

The main initial condition is uniform, at rest and neutral. The optional perturbation sets **both** densities to $n_0[1+\delta\sin(2\pi(X+2Y))]$ with centered coordinates $X=x/L-1/2$, $Y=y/L-1/2$. The choice of a wave with both x and y variation breaks the initial square symmetry while keeping the mean unchanged. It is a sensitivity check. No noise or rotation is imposed in the primary runs.

### Reconstructed inputs

| Choice | Basis and uncertainty |
|---|---|
| $n_0=2.8\times10^{15}$ m⁻³ | The contour-based mean electron density in Fig. 2 is about 2.6 × 10¹⁵ m⁻³. Conserved ion density should exceed that mean because of sheath charge. The exact initial density is unknown. |
| Side $L=8$ mm | At 2 eV the argon ion sound speed is about 2.2 km/s. The observed change over 1–3 μs suggests a half-width of a few mm. The plots carry no length axis. We chose a compact box in this range to resolve the initial Debye length on a CPU. |
| $\phi=0$ V on the four faces | Common grounded-wall choice. The paper gives no explicit potential boundary condition. |
| Kinetic fluxes | The outgoing moments follow the shifted-Maxwellian integral in [Sahu et al. (2020), §II.D, Eq. (17)](https://doi.org/10.1063/5.0021474). We assume no incoming particles, no separate sheath transmission factor and no secondary emission. See the [comparison with Ref. 15](PARAMETERS.md#what-ref-15-establishes). |
| 64 cells per side, limiter 2, CFL 0.45 | Numerical choices for these runs. The paper does not specify the resolution, time step or limiter parameters. |

### Wall moments and source

At an actual wall face let $u$ be the outward velocity, $v$ the tangential velocity, $c^2=eT/m$ the one-component thermal variance, and $a=u/c$. Define the normal moments over positive molecular velocities by

$$
I_0=\tfrac12\operatorname{erfc}(-a/\sqrt{2}),\qquad
I_1=u I_0+c\exp(-a^2/2)/\sqrt{2\pi},\qquad
I_j=u I_{j-1}+(j-1)c^2 I_{j-2}\quad (j=2,3).
$$

The outward number, normal number momentum, tangential number momentum and energy fluxes are

$$
n\left(I_1,\ I_2,\ v I_1,\ \tfrac{m}{2}[I_3+(v^2+2c^2)I_1]\right).
$$

There are two transverse **thermal** degrees of freedom even in this 2D model. At rest each escaping particle carries $2eT$ on average. Wall states are the adjacent cell averages. The sum of all outward ion number fluxes times their respective wall lengths, divided by box area, sets $S$ uniformly for both species at **each Runge–Kutta stage**. Corner cells contribute two different faces. This conserves the integrated ion number and allows net positive charge to develop.

## Numerical scheme

* `src/model.hpp` stores number density, two number-momentum components and electron total energy in separate arrays. Units are $n_0$, cell width $h$, speed $v_0=\sqrt{e(1\,\mathrm{V})/m_e}$, time $h/v_0$ and energy density $n_0 e(1\,\mathrm{V})$. In particular, electron pressure in code units is $nT$, ion pressure divided by mass in the momentum flux is $(m_e/m_i)nT_i$.
* Conservative piecewise-linear MUSCL reconstruction uses generalized minmod on the left difference times θ, centered difference, and right difference times θ. Boundary cells have zero slope normal to the wall. If either reconstructed electron state has nonpositive internal energy the code sets all its slopes in that direction to zero. A nonpositive density or temperature in an RK stage stops the calculation. No floor or energy reset is applied.
* At interior faces the flux is $[F(U_L)+F(U_R)-\alpha(U_R-U_L)]/2$. The global speed $\alpha$ is the maximum cell value of normal speed magnitude plus sound speed for that species and direction. Ion and isothermal sound speeds use $\gamma=1$. The unsplit SSPRK(3,3) step uses the smaller bound from the fastest directional characteristic and the maximum electron upper-hybrid frequency. The input CFL factor multiplies that bound. Output times can further shorten the step.
* The Poisson solve uses FFTW sine transforms II and III on cell centers with odd reflection at the walls. The positive five-point operator multiplied by $h^2$ has eigenvalues $4[\sin^2(k\pi/2N)+\sin^2(l\pi/2N)]$, for $k,l=1,\ldots,N$. This direct solver replaces the paper's HYPRE/MPI implementation. Centered differences give the electric field with the same odd extension. Field solves occur at all three stages and before saving each snapshot.
* The initial Debye length is approximately 199 μm. The main spacing is 125 μm. Local Debye lengths can be much shorter, especially where the plasma cools and compresses. A small initial $h/\lambda_D$ alone does not demonstrate convergence.

## Electrical work audit

The energy equation uses the pointwise source $-e n_e\mathbf u_e\cdot\mathbf E$. Numerical diffusion and reconstruction in the continuity equation mean that the transported current differs from the current obtained from cell momenta. To quantify this, `src/work.cpp` reads each selected energy-equation snapshot and re-evaluates its semi-discrete right-hand side. For the grounded box, discrete summation by parts gives an independent estimate of electron work based on the actual particle fluxes. In units of eV per recycled ion-electron pair the two measurements are

$$
W_{\rm cell} = -\frac{\sum n_e\mathbf u_e\cdot\mathbf E}{\sum S},\qquad
W_{\rm flux} = \frac{\sum\phi\,(\partial_t n_e - S)}{\sum S}.
$$

Each sum is over equal-area cells. The derivative is the solver residual, not a difference between snapshots. A constant face potential of zero removes the boundary term. The electrical work mismatch is the difference of these two values. This is an instantaneous discrete diagnostic, not an accumulated error. `work.csv` also includes the electron wall energy outflow and rate of change in total electron energy in the same units. The audit checks that the latter equals $3+W_{\rm cell}-W_{\rm wall}$. Use it only for the energy runs with the study's mesh geometry, limiter and density scale.

At 10 μs the 64 × 64 baseline has $W_{\rm cell}\approx-0.77$ and $W_{\rm flux}\approx-5.05$ eV per pair. The cell-based update therefore removes too little electron energy relative to its own transport. Strong numerical diffusion in steep sheaths is a plausible contributor. This observation concerns this implementation, not an energy audit of the published code. Simply substituting a face-work expression during development produced negative internal energy near the boundary on coarse meshes. The delivered solver keeps the stated pointwise source. A future scheme should couple momentum, particle flux, work and wall energetics while preserving positivity.

## Evidence and interpretation

`make test` exercises a manufactured sine solution for the potential and both electric-field components. The interior fluid test uses a neutral smooth exponential density with nonzero flow in both directions and analytic momentum divergence. On 24 and 48 cells per side the observed orders were 2.00 and 1.97. Other tests integrate shifted Maxwellian fluxes, check electric and magnetic signs, source and wall budgets, evolve sheaths with both closures and test angular diagnostics. They do not establish convergence of the coupled long-time solutions.

`verify.py` checks the expected times, grid, initial conditions, field, positivity, ion inventory and discrete Poisson residual of every stored frame. It checks the isothermal constraint and all 23 comparison keys. `analyze.py` samples 256 angles on a ring at $r=0.30L$. A normalized amplitude is $|\hat n_m|/\hat n_0$ with no extra factor of two. A crest phase is $-\arg(\hat n_m)/m$, modulo $360^\circ/m$. Sampling can alias fast motion and a weak mode gives an unreliable phase. Negative tangential velocity means clockwise flow. The quarter-turn residual is $\|n_e-R_{90}n_e\|_2/\|n_e\|_2$. It detects any loss of fourfold symmetry, including an ellipse with a stationary center. It cannot uniquely identify a rotating dipole.

Symmetry breaking from uniform initial data depends on floating-point perturbations. Compiler, FFTW plan and CPU differences may change the late fields. The optional perturbation run supplies a known seed. Its quarter-turn residual grows from 0.01% to 2.55% by 7 μs. This is evidence of perturbation growth in a numerical experiment. No growth rate, convergence of onset time or dispersion relation is established.
