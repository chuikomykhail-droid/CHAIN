# Validation and benchmarks

Everything here is produced by `python scripts/bench_plots.py` from runs of
`chain_bench`; raw CSV goes to `out/bench/`. Chain length $L = 2$ m, mass
$M = 1$ kg, $g = 9.807$ m/s², fixed end A at the origin unless stated otherwise.

## Statics: catenary

B held fixed, the chain starts from the exact catenary. The tension at $t = 0$ is
compared with $T = \rho g\sqrt{a^2 + s^2}$, and the shape after 5 s of simulated
time with the exact curve.

![Static convergence](img/static_convergence.svg)

Both errors converge with order 2.00.

## Small oscillations of a hanging chain

Free lower end: the linearised problem gives $u = J_0\!\left(2\omega\sqrt{(L-l)/g}\right)$
and the frequencies

$$\omega_n = \frac{j_{0,n}}{2}\sqrt{\frac{g}{L}} .$$

With a point mass $m$ at the end ($\mu = m/M$) the mode is
$u = A\,J_0(s\sqrt{z+a}) + B\,Y_0(s\sqrt{z+a})$, $a = m/\rho$, $s = 2\omega/\sqrt g$,
with $u'(0) + \tfrac{s^2}{4}u(0) = 0$ at the mass. The initial shape is the exact
mode, and the frequency is measured from zero crossings of the tip.

![Mode frequency convergence](img/mode_frequency_convergence.svg)

| case | observed order |
|---|---|
| free end, mode 1 | 2.14 |
| free end, mode 2 | 1.82 (pre-asymptotic) |
| end mass, $\mu = 0.1$ | 1.96 |
| end mass, $\mu = 1$ | 2.03 |

![End-mass frequency](img/end_mass_frequency.svg)

From the free chain ($\mu \to 0$) to the pendulum ($\mu \to \infty$) the
fundamental frequency at $N = 400$ matches the exact value to
$2\cdot10^{-8}$ – $5\cdot10^{-6}$.

## Long run

Mode 1, tip amplitude 0.1 m, $N = 200$, 100 s (about 90 periods).

![Long-run conservation](img/long_run_conservation.svg)

The symplectic Euler energy oscillates within $\approx 1.5\cdot10^{-3}\,K_{\max}$
with a drift of $\approx 1.5\cdot10^{-4}\,K_{\max}$ over 100 s. The constraint error
stays near $2\cdot10^{-6}$ ($3\cdot10^{-6}$ without Baumgarte terms).

## Releasing the end: the whip

B, hanging at $(1.2,\ 0.5)$, is released from the catenary at $t = 1$ s; about
0.6 s later the free end cracks like a whip (tip speed ≈ 19 m/s). Without viscosity this is a genuine
singularity: the constraint error at the whip *grows* with $N$. With the viscosity
$\nu\,\mathbf r_{tll}$ and its contribution $\rho\nu\,\mathbf r_l\cdot\mathbf r_{tlll}$ to the
tension equation, it converges as $O(h)$.

That contribution is switched off by default (`ChainParams::viscousTension`,
`chain_bench --vterm 1`). With it on, interactive dragging blows up much more
often: in 30 random mouse drags with the viewer's parameters, 29 failed instead of
16 at moderate speed, and 24 instead of 6 at low speed. The third derivative of
the velocity feeds grid-scale noise back into $T$. Two equivalent forms with lower
velocity derivatives behaved the same. Without the term, the whip error at
$\nu = 0.02$ stays at 0.05–0.07 for all $N$. All runs in this document and the
README GIFs use `--vterm 1`.

![Whip constraint error](img/whip_constraint.svg)

## Ablations

![Ablation](img/ablation.svg)

(a) Baumgarte coefficients $p, q$: maximal constraint error over the first 0.5 s
after releasing B ($N = 400$, $\nu = 0.02$), before the whip:

| $p / q$ | 0 / 0 | 20 / 10 | 100 / 50 | 400 / 200 |
|---|---|---|---|---|
| error | $1.7\cdot10^{-3}$ | $3.3\cdot10^{-4}$ | $4.0\cdot10^{-4}$ | $1.9\cdot10^{-4}$ |

(b) Peak constraint error at the whip:

| $\nu$ | $N = 200$ | 400 | 800 | 1600 |
|---|---|---|---|---|
| 0 | 0.072 | 0.078 | 0.103 | 0.134 |
| 0.02 | 0.036 | 0.013 | 0.0058 | 0.0027 |

## Performance

![Performance](img/performance.svg)

One time step costs $O(N)$ (tridiagonal solve + explicit update), about
60 ns per node on a laptop CPU. The CFL condition gives $\Delta t \propto h$, so a
fixed simulated time costs $O(N^2)$.

## Where it breaks

The tension equation assumes $T \ge 0$. A chain pushed toward A faster than it
can fall goes slack, $T$ becomes negative and the problem is ill-posed: the
constraint error explodes within a few hundred steps. Typical cases: B moved
quickly toward A, or B passing under A.

A milder failure is a sharp fold. With B shaken right above A ($y_B = 1$,
$x_B = 0.3\cos\omega t$; the README GIF uses $\omega = 1.5\pi$) the chain hangs from
B, loops below A and comes back up to it. The simulation stays bounded and looks
right, but near the fold a few segments are stretched by up to 97 % at some phases
of the period. At $\omega = 2\pi$ the mean over time is ≈ 36 %; without the viscous
term in the tension equation it is 33 %, with peaks of 75 %. The fold is narrower
than the grid can resolve.

The other GIFs keep the constraint error below $6\cdot10^{-3}$, apart from short
spikes to $1.5\cdot10^{-2}$ at the fast flick of the dragged end and
$1.6\cdot10^{-2}$ at the second whip of the released chain.

The periodic GIFs show whole periods of the steady state, after the transient has
decayed: 16 s, or 8 s for the $y_B = 1$ case. The mode panels are sampled over 3, 7
and 11 periods, so each loops seamlessly, and modes 2 and 3 play about 2 % faster
than real time. The release GIF ends with a 0.6 s crossfade back to its first frame.
