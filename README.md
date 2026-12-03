# CHAIN — dynamics of an inextensible chain

A 2D simulator of a heavy inextensible chain (C++20, SDL3 viewer). The chain is
held at point A; the other end B either follows a prescribed motion, hangs free,
or carries a point mass. At every time step the tension is found from a
second-order boundary value problem that enforces the inextensibility constraint.

![Chain released from a catenary](docs/img/screenshot.png)

*The chain hung as a catenary between A and B; end B was released 0.7 s earlier.*

Demo video: https://www.youtube.com/watch?v=ewWPGWipwKA

## Model

The chain is parametrised by arc length $l \in [0, L]$, with linear density
$\rho = M/L$, tension $T(l,t)$, gravity $\mathbf g$ and air drag $\gamma < 0$:

$$\rho\,\mathbf r_{tt} = (T\,\mathbf r_l)_l + \rho\,\mathbf g + \gamma\,\mathbf r_t, \qquad |\mathbf r_l| = 1.$$

Differentiating the constraint twice in time gives a linear ODE for the tension
(with Baumgarte stabilisation $C_{tt} + p\,C_t + q^2 C = 0$, $C = |\mathbf r_l|^2 - 1$):

$$|\mathbf r_l|^2\,T_{ll} - |\mathbf r_{ll}|^2\,T + \rho\Big(|\mathbf r_{lt}|^2 + p\,\mathbf r_l\cdot\mathbf r_{lt} + \tfrac{q^2}{2}\,C\Big) + \gamma\,\mathbf r_l\cdot\mathbf r_{lt} = 0.$$

Boundary conditions for $T$ follow from the equation of motion at the ends:
fixed end A — $T_l = \rho g\,y_l$; prescribed end B — Neumann condition with the
acceleration of B; free end — $T(L) = 0$; end mass $m$ — $T_l + \frac{\rho}{m}T = 0$.

## Method

- uniform grid in $l$, second-order finite differences (one-sided at the ends);
- tension: tridiagonal system solved by the Thomas algorithm, $O(N)$ per step;
- time integration: semi-implicit (symplectic) Euler;
- time step limited by the CFL condition for transverse waves, $c = \sqrt{T_{\max}/\rho}$,
  the viewer picks the number of substeps per frame automatically;
- optional viscosity along the chain, applied by operator splitting.

## Validation (first results)

| test | result |
|---|---|
| static catenary, tension vs $\rho g\sqrt{a^2+s^2}$ | error $O(h^2)$, $3\cdot10^{-5}$ at $N=400$ |
| hanging chain, free end: frequencies vs $\omega_n = \frac{j_{0,n}}{2}\sqrt{g/L}$ | modes 1–2, error $\approx 10^{-6}$ at $N=200$–$400$, $O(h^2)$ |
| hanging chain with end mass vs exact $J_0/Y_0$ solution | error $10^{-7}$–$4\cdot10^{-6}$ at $N=400$ |

## Build

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

SDL3 is downloaded and built automatically. To build only the headless
benchmark (no SDL): `-DCHAIN_BUILD_VIEWER=OFF`.

## Run

- `chain` — viewer; the demo is selected in `main()` in `src/main.cpp`
  (drag point B, prescribed oscillation of B, Bessel mode, release of B from a catenary).
- `chain_bench` — headless runs with CSV output, e.g.

```
chain_bench mode --N 200 --duration 24 --out mode1.csv
chain_bench static --N 400 --duration 5 --profile static_profile.csv
chain_bench perf --Ns 100,400,1600,6400
```

Run `chain_bench` without arguments for the list of options.

## Known limitations

- viscosity is not yet included in the tension equation, so in violent motions
  (e.g. the whip after releasing the end) it violates the length constraint;
- negative tension (compression, slack chain) is not handled;
- the time integrator is first order.

## Layout

```
src/chain.*         chain model: initial shapes, boundary conditions, time step
src/DE2solver.*     second-order BVP solver (Thomas algorithm)
src/gridFunction.*  grid functions and finite-difference derivatives
src/main.cpp        SDL demos
src/plot*.*         SDL3 plotting window
bench/              headless benchmark (CSV output)
```
