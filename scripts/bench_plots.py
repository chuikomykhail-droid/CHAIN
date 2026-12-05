import argparse
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import j0, j1, y0, y1

import plotstyle as ps

ROOT = Path(__file__).resolve().parent.parent
G = 9.807
J0_ZEROS = [2.404825557695773, 5.520078110286311]
CERR = r"$\max_l\,\left||\mathbf{r}_l|-1\right|$"

ctx = argparse.Namespace()


def find_exe(explicit):
    if explicit:
        return Path(explicit)
    for p in ["build/chain_bench.exe", "build/Release/chain_bench.exe", "build/chain_bench"]:
        if (ROOT / p).exists():
            return ROOT / p
    found = shutil.which("chain_bench")
    if found:
        return Path(found)
    sys.exit("chain_bench not found, pass --exe")


def bench(scenario, kw, extra):
    cmd = [str(ctx.exe), scenario] + sum(([f"--{k}", str(v)] for k, v in kw.items()), []) + extra
    r = subprocess.run(cmd, capture_output=True, text=True)
    print(r.stderr.strip(), flush=True)
    return r


def run(name, scenario, **kw):
    path = ctx.data / f"{name}.csv"
    if ctx.force or not path.exists():
        bench(scenario, kw, ["--out", str(path)])
    with open(path) as f:
        meta = dict(item.split("=", 1) for item in f.readline()[2:].split())
    return pd.read_csv(path, comment="#"), meta


def run_profile(name, scenario, **kw):
    path = ctx.data / f"{name}_profile.csv"
    if ctx.force or not path.exists():
        bench(scenario, kw, ["--out", str(ctx.data / f"{name}.csv"), "--profile", str(path)])
    return pd.read_csv(path)


def tip_frequency(df):
    t, x = df.t.to_numpy(), df.tip_x.to_numpy()
    i = np.where(np.sign(x[:-1]) * np.sign(x[1:]) < 0)[0]
    tc = t[i] - x[i] * (t[i + 1] - t[i]) / (x[i + 1] - x[i])
    return np.pi / ((tc[-1] - tc[0]) / (len(tc) - 1))


def fit_order(Ns, err):
    return -np.polyfit(np.log(Ns[-3:]), np.log(err[-3:]), 1)[0]


def catenary(length, B, N):
    dx, dy = B
    r = np.sqrt(length ** 2 - dy ** 2) / dx
    xi = brentq(lambda z: np.sinh(z) / z - r, 1e-9, 50)
    a = dx / (2 * xi)
    x0 = 0.5 * dx - a * np.arctanh(dy / length)
    c = -a * np.cosh(-x0 / a)
    s = a * np.sinh(-x0 / a) + np.linspace(0, length, N + 1)
    return x0 + a * np.arcsinh(s / a), c + np.sqrt(a * a + s * s), np.sqrt(a * a + s * s)


def mass_omega(mu, length=2.0, mass=1.0):
    a = mu * length

    def resid(s):
        rt = s * np.sqrt(length + a)
        A, B = y0(rt), -j0(rt)
        r0 = s * np.sqrt(a)
        U = A * j0(r0) + B * y0(r0)
        dU = -(A * j1(r0) + B * y1(r0)) * s / (2 * np.sqrt(a))
        return dU + s * s / 4 * U

    grid = np.linspace(0.02, 3.0, 600)
    f = np.array([resid(s) for s in grid])
    k = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0][0]
    return brentq(resid, grid[k], grid[k + 1], xtol=1e-14) * np.sqrt(G) / 2


def save(fig, name):
    ps.tidy(fig)
    for ext in ctx.formats:
        fig.savefig(ctx.out / f"{name}.{ext}")
    plt.close(fig)
    print("wrote", name, flush=True)


def reference(ax, Ns, y0_, order, label):
    ax.loglog(Ns, y0_ * (Ns / Ns[0]) ** -float(order), ls=(0, (4, 3)), color=ps.LIGHT, lw=0.8, label=label)


def fig_static():
    Ns = np.array([25, 50, 100, 200, 400, 800, 1600])
    L, M, B = 2.0, 1.0, (1.2, 0.5)
    errT, drift = [], []
    for N in Ns:
        p0 = run_profile(f"static0_N{N}", "static", N=N, duration=0)
        xe, ye, sq = catenary(L, B, N)
        Tex = M / L * G * sq
        errT.append(np.max(np.abs(p0["T"] - Tex)) / Tex.max())
        p5 = run_profile(f"static5_N{N}", "static", N=N, duration=5, outdt=0.05)
        drift.append(np.max(np.hypot(p5.x - xe, p5.y - ye)))
    errT, drift = np.array(errT), np.array(drift)

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.8), constrained_layout=True)
    ax = axes[0]
    ax.loglog(Ns, errT, "o-", color=ps.INK, mfc="white", label=r"$\max|T-T_{\rm ex}|\,/\max T_{\rm ex}$")
    reference(ax, Ns, 0.5 * errT[0], 2, r"$\propto N^{-2}$")
    ax.set_xlabel(r"$N$")
    ax.set_ylabel("relative error")
    ax.legend(loc="lower left")
    ps.title(ax, "(a)", f"tension at $t=0$, order {fit_order(Ns, errT):.2f}")

    ax = axes[1]
    ax.loglog(Ns, drift, "s-", color=ps.INK, mfc="white", label=r"$\max_l|\mathbf{r}-\mathbf{r}_{\rm ex}|$")
    reference(ax, Ns, 0.5 * drift[0], 2, r"$\propto N^{-2}$")
    ax.set_xlabel(r"$N$")
    ax.set_ylabel("deviation of the shape, m")
    ax.legend(loc="lower left")
    ps.title(ax, "(b)", f"shape after 5 s, order {fit_order(Ns, drift):.2f}")
    save(fig, "static_convergence")
    return dict(N=Ns, errT=errT, drift=drift)


def fig_modes():
    Ns = np.array([25, 50, 100, 200, 400, 800])
    cases = [
        ("free end, mode 1", dict(mode=1), dict(marker="o", color=ps.INK, mfc=ps.INK, ls="-")),
        ("free end, mode 2", dict(mode=2), dict(marker="s", color=ps.GREY, mfc=ps.GREY, ls="-")),
        (r"end mass $\mu=0.1$", dict(mode=1, endmass=0.1), dict(marker="^", color=ps.INK, mfc="white", ls="--")),
        (r"end mass $\mu=1$", dict(mode=1, endmass=1.0), dict(marker="D", color=ps.GREY, mfc="white", ls="--")),
    ]
    fig, ax = plt.subplots(figsize=(4.6, 3.4), constrained_layout=True)
    table = {}
    for label, kw, style in cases:
        errs = []
        for N in Ns:
            tag = "_".join(f"{a}{b}" for a, b in kw.items())
            df, meta = run(f"mode_{tag}_N{N}", "mode", N=N, duration=15 if kw["mode"] == 1 else 7,
                           outdt=1e-3, amp=1e-3, **kw)
            wex = float(meta["omega_exact"])
            errs.append(abs(tip_frequency(df) - wex) / wex)
        errs = np.array(errs)
        table[label] = errs
        ax.loglog(Ns, errs, label=f"{label}, order {fit_order(Ns, errs):.2f}", **style)
    reference(ax, Ns, 0.4 * table[cases[0][0]][0], 2, r"$\propto N^{-2}$")
    ax.set_xlabel(r"$N$")
    ax.set_ylabel(r"$|\omega-\omega_{\rm ex}|\,/\,\omega_{\rm ex}$")
    ax.legend(loc="lower left", fontsize=8)
    ps.title(ax, "", "natural frequencies of the hanging chain")
    save(fig, "mode_frequency_convergence")
    return dict(N=Ns, **table)


def fig_endmass():
    L, M = 2.0, 1.0
    mus = np.logspace(-3, 2, 300)
    wex = np.array([mass_omega(m) for m in mus])
    sim_mu = np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30])
    sims = {}
    for N in [100, 400]:
        w = []
        for mu in sim_mu:
            df, _ = run(f"mass_mu{mu}_N{N}", "mode", N=N, endmass=mu * M, duration=8, outdt=1e-3, amp=1e-3)
            w.append(tip_frequency(df))
        sims[N] = np.array(w)
    wsim_ex = np.array([mass_omega(m) for m in sim_mu])
    w_free = J0_ZEROS[0] / 2 * np.sqrt(G / L)
    w_pend = np.sqrt(G / L)

    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.9), constrained_layout=True)
    ax = axes[0]
    ax.axhline(w_free, color=ps.LIGHT, lw=0.7, ls=(0, (4, 3)))
    ax.axhline(w_pend, color=ps.LIGHT, lw=0.7, ls=(0, (4, 3)))
    ax.text(90, w_free - 0.012, r"free end, $\frac{1}{2}j_{0,1}\sqrt{g/L}$", va="top", ha="right", fontsize=8.5, color=ps.GREY)
    ax.text(1.2e-3, w_pend + 0.012, r"pendulum, $\sqrt{g/L}$", va="bottom", fontsize=8.5, color=ps.GREY)
    ax.semilogx(mus, wex, "-", color=ps.INK, lw=1.1, label=r"exact ($J_0$, $Y_0$)")
    ax.semilogx(sim_mu, sims[400], "o", color=ps.INK, mfc="white", label=r"simulation, $N=400$")
    ax.set_xlabel(r"$\mu = m/M$")
    ax.set_ylabel(r"$\omega_1$, s$^{-1}$")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.12))
    ps.title(ax, "(a)", "first frequency vs. end mass")

    ax = axes[1]
    ax.loglog(sim_mu, np.abs(sims[100] - wsim_ex) / wsim_ex, "s--", color=ps.GREY, mfc="white", label="$N=100$")
    ax.loglog(sim_mu, np.abs(sims[400] - wsim_ex) / wsim_ex, "o-", color=ps.INK, mfc="white", label="$N=400$")
    ax.set_xlabel(r"$\mu = m/M$")
    ax.set_ylabel(r"$|\omega_1-\omega_{\rm ex}|\,/\,\omega_{\rm ex}$")
    ax.legend(loc="upper right")
    ps.title(ax, "(b)", "relative error")
    save(fig, "end_mass_frequency")
    return dict(mu=sim_mu, exact=wsim_ex, **{f"N{N}": v for N, v in sims.items()})


def fig_conservation():
    runs = {}
    for p, q in [(20, 10), (0, 0)]:
        runs[(p, q)], _ = run(f"long_p{p}_q{q}", "mode", N=200, mode=1, amp=0.1, duration=100, outdt=0.01, p=p, q=q)
    d = runs[(20, 10)]
    t = d.t.to_numpy()
    Kmax = d.kinetic.max()
    period = 2 * np.pi / (J0_ZEROS[0] / 2 * np.sqrt(G / 2.0))

    fig, axes = plt.subplots(2, 1, figsize=(6.4, 4.0), sharex=True, constrained_layout=True)
    ax = axes[0]
    rel = (d.energy - d.energy[0]).to_numpy() / Kmax * 1e3
    lo, hi = ps.envelope(t, rel, period)
    ax.fill_between(t, lo, hi, color=ps.FAINT, lw=0, label="range within one period")
    ax.plot(t, 0.5 * (lo + hi), color=ps.INK, lw=0.9, label="mid-range")
    ax.set_ylabel(r"$10^3\,(E-E_0)\,/\,K_{\max}$")
    ax.set_ylim(-1.0, 2.2)
    ax.legend(loc="upper left", ncol=2)
    ps.title(ax, "(a)", r"energy; mode 1, tip amplitude 0.1 m, $N=200$, $\gamma=\nu=0$")

    ax = axes[1]
    for (p, q), col in zip(runs, [ps.INK, ps.LIGHT]):
        _, hi = ps.envelope(t, runs[(p, q)].constraint_err.to_numpy(), period)
        ax.semilogy(t, hi, color=col, lw=1.0, label=rf"$p={p},\ q={q}$")
    ax.set_ylim(1e-7, 1e-4)
    ax.set_ylabel(CERR)
    ax.set_xlabel(r"$t$, s")
    ax.legend(loc="upper right", ncol=2)
    ps.title(ax, "(b)", "constraint error, maximum within one period")
    ax.set_xlim(0, 100)
    save(fig, "long_run_conservation")
    return dict(dE=float(np.abs(rel).max() / 1e3), C={k: float(v.constraint_err.max()) for k, v in runs.items()})


RELEASE = dict(gamma=-0.05, duration=2.2, outdt=0.002)


def fig_whip():
    Ns = [200, 400, 800, 1600]
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.9), sharey=True, constrained_layout=True)
    for ax, nu, lab in zip(axes, [0, 0.02], ["(a)", "(b)"]):
        for k, N in enumerate(Ns):
            df, _ = run(f"whip_nu{nu}_N{N}", "release", N=N, nu=nu, vterm=1, **RELEASE)
            ax.semilogy(df.t, df.constraint_err.clip(lower=1e-12), color=ps.SHADES[k + 1], lw=0.8, label=f"$N={N}$")
        ax.axvline(1.0, color=ps.FAINT, lw=0.7, zorder=0)
        ax.set_xlim(0.9, 2.2)
        ax.set_xlabel(r"$t$, s")
        ps.title(ax, lab, rf"$\nu={nu}$ m$^2$/s")
    axes[0].set_ylabel(CERR)
    axes[0].set_ylim(1e-7, 1)
    axes[1].legend(loc="lower right")
    save(fig, "whip_constraint")


def fig_ablation():
    pq = [(0, 0), (20, 10), (100, 50), (400, 200)]
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.9), constrained_layout=True)
    ax = axes[0]
    res = {}
    for k, (p, q) in enumerate(pq):
        df, _ = run(f"baum_p{p}_q{q}", "release", N=400, nu=0.02, vterm=1, p=p, q=q, gamma=-0.05, duration=1.5, outdt=0.002)
        ax.semilogy(df.t, df.constraint_err.clip(lower=1e-12), color=ps.SHADES[k + 1], lw=0.9,
                    label=f"$p={p},\\ q={q}$")
        res[(p, q)] = float(df.constraint_err.max())
    ax.axvline(1.0, color=ps.FAINT, lw=0.7, zorder=0)
    ax.set_xlim(0, 1.5)
    ax.set_xlabel(r"$t$, s")
    ax.set_ylabel(CERR)
    ax.legend(loc="upper left", fontsize=8)
    ps.title(ax, "(a)", "Baumgarte coefficients")

    ax = axes[1]
    Ns = np.array([200, 400, 800, 1600])
    peak = {}
    for k, nu in enumerate([0, 0.005, 0.02, 0.05]):
        vals = np.array([run(f"whip_nu{nu}_N{N}", "release", N=N, nu=nu, vterm=1, **RELEASE)[0].constraint_err.max()
                         for N in Ns])
        peak[nu] = vals
        ax.loglog(Ns, vals, marker=ps.MARKERS[k], color=ps.SHADES[k + 1],
                  mfc="white" if k < 2 else ps.SHADES[k + 1], label=rf"$\nu={nu}$")
    reference(ax, Ns, 0.5 * peak[0.05][0], 1, r"$\propto N^{-1}$")
    ax.set_xticks(Ns, [str(n) for n in Ns])
    ax.set_xlabel(r"$N$")
    ax.set_ylabel(r"peak constraint error")
    ax.legend(loc="lower left", fontsize=8, ncol=2)
    ps.title(ax, "(b)", "viscosity, release, $t\\leq 2.2$ s")
    save(fig, "ablation")
    return dict(baumgarte=res, peak=peak)


def fig_perf():
    path = ctx.data / "perf.csv"
    if ctx.force or not path.exists():
        r = bench("perf", {"Ns": "50,100,200,400,800,1600,3200,6400,12800", "steps": 3000}, [])
        path.write_text(r.stdout)
    d = pd.read_csv(path)
    fig, ax = plt.subplots(figsize=(4.2, 3.0), constrained_layout=True)
    ax.loglog(d.N, d.us_per_step, "o-", color=ps.INK, mfc="white", label="wall time per step")
    ax.loglog(d.N, d.us_per_step.iloc[-1] * d.N / d.N.iloc[-1], ls=(0, (4, 3)), color=ps.LIGHT, lw=0.8,
              label=r"$\propto N$")
    ax.set_xlabel(r"$N$")
    ax.set_ylabel(r"$\mu$s per time step")
    ax.legend(loc="upper left")
    ps.title(ax, "", "cost of one time step")
    save(fig, "performance")
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe")
    ap.add_argument("--data", default=str(ROOT / "out" / "bench"))
    ap.add_argument("--out", default=str(ROOT / "docs" / "img"))
    ap.add_argument("--formats", default="svg")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    ctx.exe = find_exe(a.exe)
    ctx.data = Path(a.data)
    ctx.out = Path(a.out)
    ctx.force = a.force
    ctx.formats = a.formats.split(",")
    ctx.data.mkdir(parents=True, exist_ok=True)
    ctx.out.mkdir(parents=True, exist_ok=True)
    ps.apply()

    figs = dict(static=fig_static, modes=fig_modes, endmass=fig_endmass, conservation=fig_conservation,
                whip=fig_whip, ablation=fig_ablation, perf=fig_perf)
    for name in (a.only.split(",") if a.only else list(figs)):
        res = figs[name]()
        if isinstance(res, dict):
            print(name, res, flush=True)


if __name__ == "__main__":
    main()
