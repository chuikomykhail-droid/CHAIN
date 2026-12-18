# Finite difference method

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
[validation.md](validation.md).

The model assumes the chain stays taut. Push it toward the anchor faster than it
can fall, and it goes slack ($T < 0$) and the simulation breaks down.
