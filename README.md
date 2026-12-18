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

There are two methods: finite differences ([FD](docs/fd.md)) and finite elements
([FEM](docs/fem.md)); the links lead to the derivations.

Every frame the position of end B is read from the cursor, and the chosen method
advances the chain by $K$ substeps. `chainDemo7()` shows the two side by side.

In calm motion the methods agree to millimetres. In harder cases, such as a loop
that crosses itself, FEM stays closer to the fine solution: on the loop below it is
off by at most 12 cm, FD by 28 cm ($L = 2$ m). FEM always keeps the length better.

Real-time FEM and FD against a fine (slow) FEM run:

<table>
<tr>
<td><img src="docs/img/sine.gif" width="400" alt="Calm motion: the methods agree"></td>
<td><img src="docs/img/loop.gif" width="400" alt="Fast loop: FD stretches the chain"></td>
</tr>
</table>

FD validation: [docs/validation.md](docs/validation.md).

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
