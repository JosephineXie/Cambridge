# Euler1D | Shock tube benchmarks

How much does slope reconstruction sharpen a shock tube solution? This Python project compares FORCE and SLIC against an independent exact Riemann solver for five ideal-gas flows.

![Sod shock tube](results/case1.png)

## Reproduce the figures and error table

From this directory with Python 3.10+ on macOS or Linux, run

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v
python benchmark.py
```

No external data or GPU is required. The script overwrites the five plots and [CSV](results/errors.csv). Each row reports the average absolute error at cell centres and the signed balance residuals for mass, momentum and total energy. The exact profile is sampled at centres, so these are discrete errors rather than exact cell-average errors.

## Density error at 400 cells and CFL 0.45

| Case | FORCE | SLIC |
|---|---:|---:|
| [Sod](results/case1.png) | 0.01614 | 0.00314 |
| [Double rarefaction](results/case2.png) | 0.01818 | 0.01495 |
| [Strong blast](results/case3.png) | 0.22227 | 0.07482 |
| [Reverse blast](results/case4.png) | 0.21179 | 0.07560 |
| [Colliding streams](results/case5.png) | 1.00043 | 0.26294 |

The improvement depends on time step and flow. At CFL 0.8 the double rarefaction reverses the ranking. SLIC triggers ten whole-step retries with FORCE, and density error rises to 0.04544 compared with 0.00904 for FORCE. At CFL 0.45 neither solver needs retries at 400 cells. The CSV also includes 100 and 200 cells at CFL 0.45. The solver API defaults to 0.8, so specify cfl=0.45 to reproduce the figures.

## Equations and method

For density ρ, velocity u and total energy density E, use γ = 1.4 and p = (γ−1)(E−ρu²/2).

$$
U_t+F(U)_x=0,\quad U=(ρ,ρu,E)^T,\quad F=(ρu,ρu^2+p,u(E+p))^T.
$$

Integrating over each cell gives the conservative update below, with h = Δt/Δx.

$$
U_i^{n+1}=U_i^n-h(F_{i+1/2}-F_{i-1/2}).
$$

Interior fluxes cancel on summation. Subtracting accumulated net boundary inflow from the change in domain totals gives the three balance residuals. The domain is [0,1] with the initial jump at 0.5 and zero-gradient ghost cells. See CASES in euler.py for primitive states and output times.

- FORCE averages the Lax–Friedrichs flux and the physical flux of a Richtmyer half-step state.
- SLIC limits componentwise conserved slopes with Minbee, predicts both faces by half a step and passes adjacent faces to FORCE. Its nominal second order applies to smooth regions. If density or pressure fails a positivity check the entire step is repeated at first order. A failed first-order step raises an error.
- The exact solver brackets the common star pressure, bisects the velocity mismatch, then samples shocks, contacts and centred rarefactions at (x−0.5)/t. It assumes positive initial states and excludes vacuum formation.

## Scope and attribution

AI-generated educational implementation and tests, prepared with OpenAI ChatGPT. The test inputs follow the Cambridge compressible fluid dynamics practical 4 convention. For the numerical methods see E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd edition, Springer (2009). This is a new demonstration, separate from assessed coursework.
