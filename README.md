# CHAIN

A heavy inextensible chain in 2D: C++20, an SDL3 viewer, $O(N)$ work per time step.
One end is pinned, the other you drag with the mouse, drive along a trajectory, or let go.

<p align="center"><img src="docs/img/cursor.gif" width="640" alt="End of the chain dragged with the mouse"></p>

End B on a prescribed path (the grey curve):

<table>
<tr>
<td><img src="docs/img/vertical.gif" width="400" alt="B moves vertically"></td>
<td><img src="docs/img/horizontal.gif" width="400" alt="B moves horizontally"></td>
</tr>
<tr>
<td><img src="docs/img/circle.gif" width="400" alt="B moves on a circle"></td>
<td><img src="docs/img/eight.gif" width="400" alt="B moves on a figure eight"></td>
</tr>
</table>

Let go of B, and the chain falls and cracks like a whip. Leave it hanging, and it
swings in Bessel modes:

<table>
<tr>
<td><img src="docs/img/freefall.gif" width="400" alt="Chain released and falling"></td>
<td><img src="docs/img/modes.gif" width="400" alt="Normal modes of a hanging chain"></td>
</tr>
</table>

Video of the viewer: https://www.youtube.com/watch?v=ewWPGWipwKA

## How it works

The chain is parametrised by arc length $l \in [0, L]$:

$$\rho\,\mathbf r_{tt} = (T\,\mathbf r_l)_l + \rho\,\mathbf g + \gamma\,\mathbf r_t, \qquad |\mathbf r_l| = 1 .$$

The tension $T$ is the Lagrange multiplier of inextensibility. Differentiating
$|\mathbf r_l|^2 = 1$ twice in time turns it into a linear boundary value problem
in $l$. Baumgarte terms $p, q$ pull the constraint back if it drifts:

$$T_{ll} - |\mathbf r_{ll}|^2\,T = -\rho\Big(|\mathbf r_{lt}|^2 + p\,\mathbf r_l\cdot\mathbf r_{lt} + \tfrac{q^2}{2}\big(|\mathbf r_l|^2-1\big)\Big) - \gamma\,\mathbf r_l\cdot\mathbf r_{lt} .$$

Each step solves it as a tridiagonal system, then advances $\mathbf r$ by
symplectic Euler with a CFL-limited step. The ends give the boundary conditions:
pinned, prescribed, free ($T = 0$), or a point mass.

The solver is checked against exact solutions: the catenary, the Bessel modes
$\omega_n = \tfrac{j_{0,n}}{2}\sqrt{g/L}$, and a chain with a mass on the end.
It is second order in $h$. Plots, convergence orders, ablations and timings are in
[docs/validation.md](docs/validation.md).

## Build and run

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

SDL3 is fetched automatically (`-DCHAIN_BUILD_VIEWER=OFF` skips it).

- `chain` is the viewer; pick the demo in `main()` of `src/main.cpp`.
- `chain_bench` runs headless with CSV output; run it without arguments for the options.
- `python scripts/make_gifs.py` and `python scripts/bench_plots.py` regenerate the
  GIFs and the validation plots.

The model assumes the chain stays taut. Push it toward the anchor faster than it
can fall, and it goes slack ($T < 0$) and the simulation breaks down.
