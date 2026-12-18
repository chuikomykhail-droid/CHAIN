import argparse
import subprocess
from pathlib import Path

import matplotlib as mpl
import matplotlib.path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy.special import j0

import plotstyle as ps
from bench_plots import ROOT, find_exe

G = 9.807
J0_ZEROS = [2.404825557695773, 5.520078110286311, 8.653727912911013]
FPS = 25
DPI = 200

ctx = argparse.Namespace()


def frames(name, scenario, framedt=1 / FPS, **kw):
    path = ctx.data / f"{name}_frames.csv"
    if ctx.force or not path.exists():
        cmd = [str(ctx.exe), scenario] + sum(([f"--{k}", str(v)] for k, v in kw.items()), [])
        cmd += ["--vterm", "1", "--out", str(ctx.data / f"{name}.csv"), "--frames", str(path), "--framedt", str(framedt)]
        r = subprocess.run(cmd, capture_output=True, text=True)
        print(r.stderr.strip(), flush=True)
    a = np.loadtxt(path, delimiter=",")
    n = (a.shape[1] - 1) // 3
    return a[:, 0], a[:, 1:n + 1], a[:, n + 1:2 * n + 1], a[:, 2 * n + 1:]


def grab(fig):
    fig.canvas.draw()
    return Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy())


def write_gif(images, name, color=False):
    if not color:
        images = [im.convert("L").convert("RGB") for im in images]
    palette = images[len(images) // 2].quantize(colors=32, method=Image.Quantize.MEDIANCUT)
    seq = [im.quantize(palette=palette, dither=Image.Dither.NONE) for im in images]
    path = ctx.out / f"{name}.gif"
    seq[0].save(path, save_all=True, append_images=seq[1:], duration=int(1000 / FPS), loop=0, optimize=True)
    print("wrote", path, f"{path.stat().st_size / 1e6:.2f} MB", flush=True)


def ceiling(ax, x0, y0, width, height=0.035):
    ax.plot([x0 - width / 2, x0 + width / 2], [y0, y0], color=ps.INK, lw=0.9)
    for xx in np.linspace(x0 - width / 2, x0 + width / 2, 9)[:-1]:
        ax.plot([xx, xx + height], [y0, y0 + height], color=ps.INK, lw=0.6)


def bare(ax):
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def gif_modes():
    L, slope = 2.0, 0.12
    ks = [z / np.sqrt(L) for z in J0_ZEROS]
    amps = [4 * slope / k ** 2 for k in ks]
    scales = [1.5, 8, 20]
    omegas = [z / 2 * np.sqrt(G / L) for z in J0_ZEROS]
    periods = [2 * np.pi / w for w in omegas]
    cycles = [3, 7, 11]
    step = 0.005
    data = [frames(f"gif_mode{m}", "mode", N=200, mode=m, amp=f"{a:.6g}", duration=c * T + 0.05, framedt=step)
            for m, a, c, T in zip((1, 2, 3), amps, cycles, periods)]
    nfr = int(round(cycles[0] * periods[0] * FPS))
    fig, axes = plt.subplots(1, 3, figsize=(4.0, 3.1), dpi=DPI)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.8, bottom=0.1, wspace=0.04)
    lines, dots = [], []
    l = np.linspace(0, L, 400)
    for k, ax in enumerate(axes):
        bare(ax)
        ax.set_xlim(-0.36, 0.36)
        ax.set_ylim(-2.12, 0.1)
        shape = scales[k] * amps[k] * j0(ks[k] * np.sqrt(L - l))
        ax.fill_betweenx(-l, -np.abs(shape), np.abs(shape), color="#f1f1f1", lw=0)
        ax.plot(shape, -l, color=ps.LIGHT, lw=0.7, ls=(0, (4, 3)))
        ax.plot(-shape, -l, color=ps.LIGHT, lw=0.7, ls=(0, (4, 3)))
        ax.axvline(0, color=ps.FAINT, lw=0.5, zorder=0)
        ceiling(ax, 0, 0, 0.3)
        ax.set_title(rf"$\omega_{k + 1}={omegas[k]:.3f}$", fontsize=8.5, pad=3)
        ax.text(0, -2.16, rf"$x\,\times{scales[k]:g}$", ha="center", va="top", fontsize=7.5, color=ps.GREY)
        line, = ax.plot([], [], color=ps.INK, lw=1.2, solid_capstyle="round")
        dot, = ax.plot([], [], "o", color=ps.INK, ms=3)
        lines.append(line)
        dots.append(dot)
    fig.suptitle(r"Modes of a hanging chain vs. $\pm A\,J_0\!\left(j_{0,n}\sqrt{1-l/L}\right)$", fontsize=9.5, y=0.975)
    images = []
    for i in range(nfr):
        for d, line, dot, sc, c, T in zip(data, lines, dots, scales, cycles, periods):
            j = int(np.argmin(np.abs(d[0] - i / nfr * c * T)))
            line.set_data(sc * d[1][j], d[2][j])
            dot.set_data([sc * d[1][j][-1]], [d[2][j][-1]])
        images.append(grab(fig))
    plt.close(fig)
    write_gif(images, "modes")


def ramp(t, width=1.0):
    return np.where(t < width, 0.5 * (1 - np.cos(np.pi * np.clip(t, 0, width) / width)), 1.0)


def minjerk(waypoints, dt=0.002, tail=0.5):
    t = np.arange(0, waypoints[-1][0] + tail + 1e-9, dt)
    x, y = np.empty_like(t), np.empty_like(t)
    for k, tk in enumerate(t):
        i = max(j for j, w in enumerate(waypoints) if w[0] <= tk)
        if i + 1 >= len(waypoints):
            x[k], y[k] = waypoints[-1][1:]
            continue
        (t0, x0, y0), (t1, x1, y1) = waypoints[i], waypoints[i + 1]
        s = (tk - t0) / (t1 - t0)
        s = 10 * s ** 3 - 15 * s ** 4 + 6 * s ** 5
        x[k], y[k] = x0 + (x1 - x0) * s, y0 + (y1 - y0) * s
    return t, x, y


def polar(t, r, deg):
    a = np.radians(deg)
    return t, r * np.cos(a), r * np.sin(a)


def path_frames(name, t, x, y, duration, **kw):
    path = ctx.data / f"{name}_path.csv"
    np.savetxt(path, np.c_[t, x, y], delimiter=",", fmt="%.8f")
    return frames(name, "path", path=path, duration=duration, outdt=0.01, **kw)


def limits(X, Y, aspect, margin=0.12):
    x0, x1 = min(X.min(), -0.15) - margin, max(X.max(), 0.15) + margin
    y0, y1 = Y.min() - margin, max(Y.max(), 0.05) + margin
    w, h = x1 - x0, y1 - y0
    if w / h < aspect:
        c, w = (x0 + x1) / 2, h * aspect
        x0, x1 = c - w / 2, c + w / 2
    else:
        c, h = (y0 + y1) / 2, w / aspect
        y0, y1 = c - h / 2, c + h / 2
    return (x0, x1), (y0, y1)


CURSOR = mpl.path.Path([(0, 0), (0, -16), (4, -12), (7, -19), (10, -18), (7, -11), (12, -11), (0, 0)],
                       [1, 2, 2, 2, 2, 2, 2, 79])


def chain_gif(name, t, X, Y, title, size=(4.0, 3.1), track=None, cursor=False, extra=None, pin=False,
              idx=None, stamp=True, fade=0.0):
    idx = list(range(len(t))) if idx is None else list(idx)
    fig = plt.figure(figsize=size, dpi=DPI)
    top = 1 - 0.3 / size[1]
    ax = fig.add_axes([0.01, 0.01, 0.98, top - 0.01])
    bare(ax)
    xl, yl = limits(X[idx], Y[idx], 0.98 * size[0] / ((top - 0.01) * size[1]))
    ax.set_xlim(*xl)
    ax.set_ylim(*yl)
    if pin:
        ax.plot([0], [0], "o", color=ps.INK, ms=4.5, zorder=5)
    else:
        ceiling(ax, 0, 0, 0.3)
    if track is not None:
        ax.plot(*track, color=ps.FAINT, lw=0.8, zorder=0)
    line, = ax.plot([], [], color=ps.INK, lw=1.4, solid_capstyle="round", zorder=3)
    if cursor:
        tip, = ax.plot([], [], marker=CURSOR, ms=50, mfc="white", mec=ps.INK, mew=1.5, ls="none", zorder=4)
    else:
        tip, = ax.plot([], [], "o", mfc="white", mec=ps.INK, ms=5, mew=1.0, zorder=4)
    fig.text(0.5, top + 0.02, title, ha="center", va="bottom", fontsize=9.5)
    label = ax.text(0.02, 0.03, "", transform=ax.transAxes, fontsize=8.5, color=ps.GREY)
    update = extra(ax) if extra else None
    images = []
    for i in idx:
        line.set_data(X[i], Y[i])
        tip.set_data([X[i][-1]], [Y[i][-1]])
        if stamp:
            label.set_text(f"$t = {t[i]:.2f}$ s")
        if update:
            update(i)
        images.append(grab(fig))
    m = int(fade * FPS)
    for j in range(m):
        images[len(images) - m + j] = Image.blend(images[len(images) - m + j], images[0], (j + 1) / (m + 1))
    plt.close(fig)
    write_gif(images, name)


def periodic(name, x, y, omega, title, cycles, settle=16.0, N=300, nu=0.01, gamma=-0.3, pin=False):
    period = 2 * np.pi / omega
    per = int(round(period * FPS))
    duration = settle + cycles * period + 0.2
    t = np.arange(0, duration + 0.5, 0.002)
    tf, X, Y, T = path_frames(name, t, x(t), y(t), duration, N=N, nu=nu, gamma=gamma, framedt=period / per)
    i0 = int(np.argmin(np.abs(tf - settle)))
    tt = np.linspace(0, period, 400)
    chain_gif(name, tf, X, Y, title, track=(x(tt + settle), y(tt + settle)), pin=pin,
              idx=range(i0, i0 + cycles * per), stamp=False)


def gif_vertical():
    periodic("vertical", lambda t: 1.2 + 0 * t, lambda t: 0.35 * ramp(t) * np.sin(5 * t), 5.0,
             r"$x_B = \mathrm{const},\ \ y_B = 0.35\,\sin 5t$", cycles=5)


def gif_horizontal():
    w = 1.5 * np.pi
    periodic("horizontal", lambda t: 0.3 * np.cos(w * t), lambda t: 1.0 + 0 * t, w,
             r"$y_B = 1,\ \ x_B = 0.3\,\cos 1.5\pi t$", cycles=5, settle=8.0, N=400, nu=0.005, gamma=-2, pin=True)


def gif_circle():
    periodic("circle", lambda t: 1.0 + 0.3 * ramp(t) * np.sin(3 * t), lambda t: -0.3 + 0.3 * ramp(t) * (1 - np.cos(3 * t)),
             3.0, r"circle: $r = 0.3$, $\omega = 3$", cycles=3)


def gif_eight():
    periodic("eight", lambda t: 1.0 + 0.35 * ramp(t) * np.sin(3 * t), lambda t: -0.3 + 0.2 * ramp(t) * np.sin(6 * t),
             3.0, r"figure eight: $x_B \propto \sin 3t,\ \ y_B \propto \sin 6t$", cycles=3)


def gif_cursor():
    waypoints = [polar(0, 1.45, 20), polar(0.4, 1.45, 20), polar(1.5, 1.75, -35), polar(2.0, 1.75, -35),
                 polar(3.0, 1.6, 30), polar(3.4, 1.6, 30), polar(3.65, 1.92, 15), polar(5.2, 1.6, -15),
                 polar(6.4, 1.75, -50), polar(6.7, 1.75, -50), polar(8.0, 1.45, 20)]
    t, x, y = minjerk(waypoints, tail=3.0)
    tf, X, Y, T = path_frames("cursor", t, x, y, 10.5, N=400, nu=0.02, gamma=-1)
    chain_gif("cursor", tf, X, Y, "End B dragged with the mouse", size=(6.4, 3.6), cursor=True, stamp=False)


def gif_freefall():
    t0, B = 0.3, (1.9, 0.0)
    t, X, Y, T = frames("freefall", "release", N=800, nu=0.05, gamma=-0.1, bx=B[0], by=B[1], release=t0,
                        duration=5, outdt=0.002, framedt=0.5 / FPS)
    tip = pd.read_csv(ctx.data / "freefall.csv", comment="#")

    def extra(ax):
        ax.plot(X[0], Y[0], color=ps.LIGHT, lw=0.7, ls=(0, (4, 3)))
        trail, = ax.plot([], [], color=ps.LIGHT, lw=0.6)
        ghost, = ax.plot([], [], "o", mfc="none", mec=ps.GREY, ms=5, mew=0.8)
        label = ax.text(0, 0, "", fontsize=8, color=ps.GREY, ha="right", va="center")

        def update(i):
            seg = tip[(tip.t > t[i] - 0.8) & (tip.t <= t[i] + 1e-9)]
            trail.set_data(np.append(seg.tip_x.to_numpy(), X[i][-1]), np.append(seg.tip_y.to_numpy(), Y[i][-1]))
            s = max(t[i] - t0, 0)
            gy = B[1] - 0.5 * G * s * s
            ghost.set_data([B[0]] if s > 0 else [], [gy] if s > 0 else [])
            label.set_position((B[0] - 0.1, gy))
            label.set_text("free fall" if s > 0.2 else "")
        return update

    chain_gif("freefall", t, X, Y, "End B released (half speed)", size=(4.0, 3.1), extra=extra, fade=0.6)


def compare(name, t, x, y, duration, title, slow, ref_dt, start=0.0, digits=1, stamp=True, fade=0.0, fd_lw=1.4):
    runs = [("ref", "FEM, $N=800$, fine step", dict(color=ps.FAINT, lw=6.5, zorder=2),
             dict(method="fem", N=800, dt=ref_dt, adaptive=0)),
            ("fd", "FD, $N=200$", dict(color=ps.ACCENT, lw=fd_lw, zorder=3), dict(method="fd", N=200)),
            ("fem", "FEM, $N=200$", dict(color=ps.INK, lw=1.4, zorder=4),
             dict(method="fem", N=200, dt=1 / 960, adaptive=0))]
    data = [path_frames(f"{name}_{run}", t, x, y, duration, nu=0.003, gamma=-2.8, framedt=1 / (slow * FPS), **kw)
            for run, _, _, kw in runs]
    n = min(len(d[0]) for d in data)
    first = int(round(start * slow * FPS))
    size = (4.0, 3.1)
    fig = plt.figure(figsize=size, dpi=DPI)
    top = 1 - 0.3 / size[1]
    ax = fig.add_axes([0.01, 0.01, 0.98, top - 0.01])
    bare(ax)
    xl, yl = limits(np.concatenate([d[1][first:n].ravel() for d in data]),
                    np.concatenate([d[2][first:n].ravel() for d in data]), 0.98 * size[0] / ((top - 0.01) * size[1]))
    ax.set_xlim(*xl)
    ax.set_ylim(*yl)
    ceiling(ax, 0, 0, 0.3)
    ax.plot(x, y, color=ps.FAINT, lw=0.8, zorder=0)
    lines = [ax.plot([], [], solid_capstyle="round", solid_joinstyle="round", label=label, **style)[0]
             for _, label, style, _ in runs]
    tip, = ax.plot([], [], "o", mfc="white", mec=ps.INK, ms=5, mew=1.0, zorder=5)
    fig.text(0.5, top + 0.02, title, ha="center", va="bottom", fontsize=9.5)
    ax.legend(loc="upper left", fontsize=8, borderaxespad=0.2)
    label = ax.text(0.02, 0.03, "", transform=ax.transAxes, fontsize=8.5, color=ps.GREY)
    errs = [ax.text(0.98, yy, "", transform=ax.transAxes, fontsize=8.5, color=color, ha="right")
            for yy, color in ((0.08, ps.ACCENT), (0.03, ps.INK))]
    images = []
    for i in range(first, n):
        for line, d in zip(lines, data):
            line.set_data(d[1][i], d[2][i])
        tip.set_data([data[0][1][i][-1]], [data[0][2][i][-1]])
        if stamp:
            label.set_text(f"$t = {data[0][0][i]:.2f}$ s")
        for err, method, d in zip(errs, ("FD", "FEM"), data[1:]):
            stretch = np.hypot(np.diff(d[1][i]), np.diff(d[2][i])).sum() / 2.0 - 1
            err.set_text(rf"{method} length error: ${abs(100 * stretch):.{digits}f}\,\%$")
        images.append(grab(fig))
    m = int(fade * FPS)
    for j in range(m):
        images[j - m] = Image.blend(images[j - m], images[0], (j + 1) / (m + 1))
    plt.close(fig)
    write_gif(images, name, color=True)


def gif_loop():
    t = np.arange(0, 2.0, 0.001)
    s = np.clip((t - 0.1) / 0.6, 0, 1)
    a = 2 * np.pi * s * s * (3 - 2 * s)
    compare("loop", t, 0.85 + 0.35 * np.cos(a), 0.5 + 0.35 * np.sin(a), 1.5, "Fast loop of end B (1/6 speed)",
            slow=6, ref_dt=1 / 15360, fade=0.6)


def gif_sine():
    t = np.arange(0, 6.5, 0.001)
    compare("sine", t, 0.9 + 0.3 * np.cos(2 * np.pi * t), 0.5 + 0 * t, 5.99,
            r"$x_B = 0.9 + 0.3\,\cos 2\pi t$ (1/3 speed)", slow=3, ref_dt=1 / 3840, start=5.0, digits=2, stamp=False, fd_lw=3.2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe")
    ap.add_argument("--data", default=str(ROOT / "out" / "bench"))
    ap.add_argument("--out", default=str(ROOT / "docs" / "img"))
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    ctx.exe = find_exe(a.exe)
    ctx.data = Path(a.data)
    ctx.out = Path(a.out)
    ctx.force = a.force
    ctx.data.mkdir(parents=True, exist_ok=True)
    ctx.out.mkdir(parents=True, exist_ok=True)
    ps.apply()
    gifs = dict(cursor=gif_cursor, vertical=gif_vertical, horizontal=gif_horizontal, circle=gif_circle,
                eight=gif_eight, freefall=gif_freefall, modes=gif_modes, loop=gif_loop, sine=gif_sine)
    for name in (a.only.split(",") if a.only else list(gifs)):
        gifs[name]()


if __name__ == "__main__":
    main()
