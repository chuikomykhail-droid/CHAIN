#include "chain/chain.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double g = 9.807;

const char* kUsage = R"(chain_bench — headless runs of the chain model, CSV output

usage: chain_bench <scenario> [--key value ...]

scenarios:
  static    catenary between A=(0,0) and B=(bx,by), B held fixed
  mode      vertical chain hanging from A=(0,0), initial shape = Bessel mode,
            free end (or end mass if --endmass > 0)
  release   catenary between A and B, end B released at t = --release
  drive     catenary between A and B, B oscillates: B0 + ramp(t) (dx, dy) sin(omega t)
  path      catenary between A and B(0), B follows the trajectory from --path
  perf      steps per second for a list of N (--Ns), static scenario

options (defaults in brackets):
  --N 200          grid intervals          --length 2      chain length, m
  --mass 1         chain mass, kg          --duration 10   simulated time, s
  --method fd      fd = finite differences, fem = finite elements
  --gamma 0        air drag (<0)           --nu 0          viscosity along the chain
  --p 20 --q 10    Baumgarte coefficients
  --vterm 0        1 = viscous term rho*nu*(r_l . r_tlll) in the tension equation
  --dt 0           fixed time step; 0 = StableDt(cfl) at t=0
  --cfl 0.25       safety factor for StableDt
  --adaptive 0     1 = recompute StableDt(cfl) every step (default 1 for release, drive, path)
  --mode 1         mode number (mode)
  --amp 1e-3       tip displacement of the initial mode, m (mode)
  --endmass 0      point mass at the free end, kg (mode, release); in mode the
                   initial shape is then the exact J0/Y0 mode of the loaded chain
  --bx 1.2 --by 0.5  position of B (static, release)
  --release 1      release time, s (release)
  --dx 0.2 --dy 0  amplitude of the motion of B, m (drive)
  --omega 2.66     angular frequency of the motion of B, 1/s (drive)
  --ramp 1         time over which the amplitude grows smoothly to full, s (drive)
  --path FILE      CSV rows t,x,y of B on a uniform time grid, cubic interpolation;
                   B stays at the last point afterwards (path)
  --outdt 1e-3     output sampling interval, s
  --out FILE       CSV time series (default: stdout)
  --profile FILE   CSV of the final state along the chain: l,x,y,vx,vy,T
  --frames FILE    CSV of snapshots, one row per frame: t, x[0..N], y[0..N], T[0..N]
  --framedt 0.0333 interval between snapshots, s
  --Ns 100,200,400,800,1600,3200   grid sizes (perf)
  --steps 2000     steps per grid size (perf)
)";

struct Options
{
    std::string scenario;
    std::map<std::string, std::string> kv;

    double num(const std::string& key, double def) const
    {
        auto it = kv.find(key);
        return it == kv.end() ? def : std::atof(it->second.c_str());
    }
    std::string str(const std::string& key, const std::string& def) const
    {
        auto it = kv.find(key);
        return it == kv.end() ? def : it->second;
    }
    bool has(const std::string& key) const { return kv.count(key) > 0; }
};

bool parse(int argc, char** argv, Options& o)
{
    if (argc < 2) return false;
    o.scenario = argv[1];
    if (o.scenario == "-h" || o.scenario == "--help") return false;
    for (int i = 2; i < argc; i++)
    {
        std::string k = argv[i];
        if (k.rfind("--", 0) != 0 || i + 1 >= argc)
        {
            std::fprintf(stderr, "bad argument: %s\n", k.c_str());
            return false;
        }
        o.kv[k.substr(2)] = argv[++i];
    }
    return true;
}

struct Metrics
{
    double tipX, tipY, tipVx, tipVy;
    double Tmax, Tmin, TA;
    double constraintErr;
    double kinetic, potential;
};

Metrics measure(const Chain& c, double rho, double h, double endMass)
{
    const auto& x = c.R[0].F;
    const auto& y = c.R[1].F;
    const auto& vx = c.V(0).F;
    const auto& vy = c.V(1).F;
    const auto& vz = c.V(2).F;
    const auto& T = c.Tension();
    int N = (int)x.size() - 1;

    Metrics m{};
    m.tipX = x[N];
    m.tipY = y[N];
    m.tipVx = vx[N];
    m.tipVy = vy[N];
    m.Tmax = *std::max_element(T.begin(), T.end());
    m.Tmin = *std::min_element(T.begin(), T.end());
    m.TA = T[0];

    for (int i = 0; i <= N; i++)
    {
        double e = std::abs(std::hypot(c.R[0].D1[i], c.R[1].D1[i], c.R[2].D1[i]) - 1);
        m.constraintErr = std::max(m.constraintErr, e);
        double w = (i == 0 || i == N) ? 0.5 : 1.0;
        m.kinetic += w * rho * h * 0.5 * (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
        m.potential += w * rho * h * g * y[i];
    }
    m.kinetic += endMass * 0.5 * (vx[N] * vx[N] + vy[N] * vy[N] + vz[N] * vz[N]);
    m.potential += endMass * g * y[N];
    return m;
}

struct MassMode
{
    double s, a, A, B;

    double U(double z) const
    {
        double r = s * std::sqrt(z + a);
        return A * std::cyl_bessel_j(0.0, r) + B * std::cyl_neumann(0.0, r);
    }
    double dU(double z) const
    {
        double q = std::sqrt(z + a), r = s * q;
        return -(A * std::cyl_bessel_j(1.0, r) + B * std::cyl_neumann(1.0, r)) * s / (2 * q);
    }
};

MassMode makeMassMode(double s, double a, double length)
{
    double r = s * std::sqrt(length + a);
    return {s, a, std::cyl_neumann(0.0, r), -std::cyl_bessel_j(0.0, r)};
}

double massResidual(double s, double a, double length)
{
    MassMode md = makeMassMode(s, a, length);
    return md.dU(0) + s * s / 4 * md.U(0);
}

double massRoot(double a, double length, int mode)
{
    double s0 = 0.02, f0 = massResidual(s0, a, length);
    int found = 0;
    for (double s = s0 + 0.005; s < 60; s += 0.005)
    {
        double f = massResidual(s, a, length);
        if ((f < 0) != (f0 < 0) && ++found == mode)
        {
            double lo = s0, hi = s;
            for (int it = 0; it < 200; it++)
            {
                double mid = 0.5 * (lo + hi);
                if ((massResidual(mid, a, length) < 0) == (massResidual(lo, a, length) < 0)) lo = mid; else hi = mid;
            }
            return 0.5 * (lo + hi);
        }
        s0 = s;
        f0 = f;
    }
    return NAN;
}

double setMassMode(Chain& c, double length, int N, double rho, double endMass, int mode, double amp)
{
    double s = massRoot(endMass / rho, length, mode);
    MassMode md = makeMassMode(s, endMass / rho, length);
    double u0 = md.U(0), h = length / N;
    constexpr int K = 64;
    std::vector<double> xs(N + 1), ys(N + 1);
    for (int i = 0; i < N; i++)
    {
        double dy = 0;
        for (int j = 0; j < K; j++)
        {
            double sl = -amp * md.dU(length - (i * h + (j + 0.5) * h / K)) / u0;
            dy -= std::sqrt(std::max(1 - sl * sl, 0.0)) * h / K;
        }
        xs[i + 1] = amp * md.U(length - (i + 1) * h) / u0;
        ys[i + 1] = ys[i] + dy;
    }
    xs[0] = 0;
    c.SetShape(xs, ys, std::vector<double>(xs.size(), 0.0));
    c.SetEndMass(endMass);
    return s * std::sqrt(g) / 2;
}

double driveOffset(double t, double amp, double omega, double ramp)
{
    double r = (ramp > 0 && t < ramp) ? 0.5 * (1 - std::cos(std::numbers::pi * t / ramp)) : 1.0;
    return amp * r * std::sin(omega * t);
}

struct Path
{
    std::vector<double> t, x, y;

    bool load(const std::string& file)
    {
        FILE* f = std::fopen(file.c_str(), "r");
        if (!f) return false;
        char buf[256];
        while (std::fgets(buf, sizeof buf, f))
        {
            double a, b, c;
            if (std::sscanf(buf, "%lf,%lf,%lf", &a, &b, &c) == 3)
            {
                t.push_back(a);
                x.push_back(b);
                y.push_back(c);
            }
        }
        std::fclose(f);
        return t.size() >= 2;
    }

    double at(const std::vector<double>& v, double s) const
    {
        int n = (int)t.size();
        double step = (t[n - 1] - t[0]) / (n - 1);
        double u = std::clamp((s - t[0]) / step, 0.0, (double)(n - 1));
        int i = std::min((int)u, n - 2);
        u -= i;
        auto p = [&](int k) { return v[std::clamp(k, 0, n - 1)]; };
        double p0 = p(i - 1), p1 = p(i), p2 = p(i + 1), p3 = p(i + 2);
        double m1 = 0.5 * (p2 - p0), m2 = 0.5 * (p3 - p1);
        double u2 = u * u, u3 = u2 * u;
        return (2 * u3 - 3 * u2 + 1) * p1 + (u3 - 2 * u2 + u) * m1 + (-2 * u3 + 3 * u2) * p2 + (u3 - u2) * m2;
    }
};

void writeFrame(FILE* f, double t, const Chain& c)
{
    std::fprintf(f, "%.6f", t);
    for (double v : c.R[0].F) std::fprintf(f, ",%.7g", v);
    for (double v : c.R[1].F) std::fprintf(f, ",%.7g", v);
    for (double v : c.Tension()) std::fprintf(f, ",%.6g", v);
    std::fprintf(f, "\n");
}

void writeRow(FILE* f, double t, const Metrics& m)
{
    std::fprintf(f, "%.9g,%.12g,%.12g,%.9g,%.9g,%.9g,%.9g,%.9g,%.6e,%.12g,%.12g,%.12g\n",
                 t, m.tipX, m.tipY, m.tipVx, m.tipVy, m.Tmax, m.Tmin, m.TA,
                 m.constraintErr, m.kinetic, m.potential, m.kinetic + m.potential);
}

void writeProfile(const std::string& path, const Chain& c, double h)
{
    FILE* f = std::fopen(path.c_str(), "w");
    if (!f) { std::fprintf(stderr, "cannot open %s\n", path.c_str()); return; }
    std::fprintf(f, "l,x,y,vx,vy,T\n");
    for (size_t i = 0; i < c.R[0].F.size(); i++)
        std::fprintf(f, "%.12g,%.15g,%.15g,%.12g,%.12g,%.12g\n", i * h, c.R[0].F[i], c.R[1].F[i],
                     c.V(0).F[i], c.V(1).F[i], c.Tension()[i]);
    std::fclose(f);
}

int runPerf(const Options& o)
{
    std::vector<int> Ns;
    std::stringstream ss(o.str("Ns", "100,200,400,800,1600,3200"));
    for (std::string tok; std::getline(ss, tok, ',');) Ns.push_back(std::atoi(tok.c_str()));
    int steps = (int)o.num("steps", 2000);
    double length = o.num("length", 2), mass = o.num("mass", 1);
    double A[3] = {0, 0, 0}, B[3] = {o.num("bx", 1.2), o.num("by", 0.5), 0};

    std::printf("N,steps,seconds,steps_per_s,us_per_step,ns_per_node\n");
    for (int N : Ns)
    {
        Chain c(length, N, mass, {.gamma = o.num("gamma", 0), .nu = o.num("nu", 0),
                                  .p = o.num("p", 20), .q = o.num("q", 10),
                                  .viscousTension = o.num("vterm", 0) != 0});
        c.SetCatenary(A, B);
        double dt = c.StableDt(o.num("cfl", 0.25));
        double dB[3] = {0, 0, 0};
        for (int s = 0; s < steps / 10; s++) c.Update(dB, dt);
        auto t0 = std::chrono::steady_clock::now();
        for (int s = 0; s < steps; s++) c.Update(dB, dt);
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("%d,%d,%.6f,%.1f,%.3f,%.2f\n", N, steps, sec, steps / sec, 1e6 * sec / steps,
                    1e9 * sec / steps / (N + 1));
    }
    return 0;
}

}

int main(int argc, char** argv)
{
    Options o;
    if (!parse(argc, argv, o))
    {
        std::fputs(kUsage, stderr);
        return 1;
    }
    if (o.scenario == "perf") return runPerf(o);
    if (o.scenario != "static" && o.scenario != "mode" && o.scenario != "release" && o.scenario != "drive" && o.scenario != "path")
    {
        std::fprintf(stderr, "unknown scenario: %s\n\n%s", o.scenario.c_str(), kUsage);
        return 1;
    }

    int N = (int)o.num("N", 200);
    double length = o.num("length", 2), mass = o.num("mass", 1);
    double rho = mass / length, h = length / N;
    double endMass = o.num("endmass", 0);
    double duration = o.num("duration", 10), cfl = o.num("cfl", 0.25);
    double outDt = o.num("outdt", 1e-3), release = o.num("release", 1);
    bool moving = o.scenario == "drive" || o.scenario == "path";
    bool adaptive = o.num("adaptive", (o.scenario == "release" || moving) ? 1 : 0) != 0;

    ChainParams prm{.gamma = o.num("gamma", 0), .nu = o.num("nu", 0),
                    .p = o.num("p", 20), .q = o.num("q", 10),
                                  .viscousTension = o.num("vterm", 0) != 0,
                    .method = o.str("method", "fd") == "fem" ? Method::FEM : Method::FiniteDifference};
    Chain c(length, N, mass, prm);

    double A[3] = {0, 0, 0}, B[3] = {o.num("bx", 1.2), o.num("by", 0.5), 0};
    Path path;
    if (o.scenario == "path")
    {
        if (!path.load(o.str("path", "")))
        {
            std::fprintf(stderr, "cannot read path file '%s'\n", o.str("path", "").c_str());
            return 1;
        }
        B[0] = path.at(path.x, 0);
        B[1] = path.at(path.y, 0);
    }
    int mode = (int)o.num("mode", 1);
    double omegaExact = 0;
    if (o.scenario == "mode")
    {
        if (endMass > 0)
        {
            omegaExact = setMassMode(c, length, N, rho, endMass, mode, o.num("amp", 1e-3));
        }
        else
        {
            constexpr double j0[] = {2.404825557695773, 5.520078110286311, 8.653727912911013,
                                     11.79153443901428, 14.93091770848779};
            c.SetHangingMode(A, mode, o.num("amp", 1e-3));
            c.SetFreeEnd(true);
            omegaExact = j0[std::clamp(mode, 1, 5) - 1] / 2 * std::sqrt(g / length);
        }
    }
    else
    {
        c.SetCatenary(A, B);
    }
    double massInEnergy = (o.scenario == "mode") ? endMass : 0;

    double fixedDt = o.num("dt", 0);
    if (fixedDt <= 0) fixedDt = c.StableDt(cfl);

    FILE* out = stdout;
    std::string outPath = o.str("out", "");
    if (!outPath.empty())
    {
        out = std::fopen(outPath.c_str(), "w");
        if (!out) { std::fprintf(stderr, "cannot open %s\n", outPath.c_str()); return 1; }
    }

    std::fprintf(out, "# scenario=%s N=%d length=%g mass=%g gamma=%g nu=%g p=%g q=%g vterm=%d cfl=%g dt=%.6e adaptive=%d",
                 o.scenario.c_str(), N, length, mass, prm.gamma, prm.nu, prm.p, prm.q, (int)prm.viscousTension, cfl, fixedDt, (int)adaptive);
    if (o.scenario == "mode") std::fprintf(out, " mode=%d amp=%g endmass=%g omega_exact=%.15g", mode, o.num("amp", 1e-3), endMass, omegaExact);
    else std::fprintf(out, " bx=%g by=%g", B[0], B[1]);
    if (o.scenario == "release") std::fprintf(out, " release=%g endmass=%g", release, endMass);
    double driveX = o.num("dx", 0.2), driveY = o.num("dy", 0), omega = o.num("omega", 2.66), ramp = o.num("ramp", 1);
    if (o.scenario == "drive") std::fprintf(out, " dx=%g dy=%g omega=%g ramp=%g", driveX, driveY, omega, ramp);
    if (o.scenario == "path") std::fprintf(out, " path=%s", o.str("path", "").c_str());
    std::fprintf(out, "\n");
    std::fprintf(out, "t,tip_x,tip_y,tip_vx,tip_vy,T_max,T_min,T_A,constraint_err,kinetic,potential,energy\n");

    FILE* frames = nullptr;
    std::string framesPath = o.str("frames", "");
    double frameDt = o.num("framedt", 1.0 / 30), nextFrame = frameDt;
    if (!framesPath.empty())
    {
        frames = std::fopen(framesPath.c_str(), "w");
        if (!frames) { std::fprintf(stderr, "cannot open %s\n", framesPath.c_str()); return 1; }
        writeFrame(frames, 0, c);
    }

    Metrics m0 = measure(c, rho, h, massInEnergy);
    writeRow(out, 0, m0);
    double E0 = m0.kinetic + m0.potential, maxDE = 0, maxCerr = m0.constraintErr;

    double t = 0, nextOut = outDt;
    long steps = 0;
    bool released = false, blown = false;
    auto wall0 = std::chrono::steady_clock::now();

    while (t < duration - 1e-12)
    {
        if (o.scenario == "release" && !released && t >= release)
        {
            if (endMass > 0) c.SetEndMass(endMass); else c.SetFreeEnd(true);
            released = true;
            massInEnergy = endMass;
        }

        double dt = adaptive ? std::min(c.StableDt(cfl), fixedDt * 4) : fixedDt;
        if (!moving) dt = std::min(dt, duration - t);
        double dB[3] = {0, 0, 0};
        if (o.scenario == "drive")
        {
            dB[0] = driveOffset(t + dt, driveX, omega, ramp) - driveOffset(t, driveX, omega, ramp);
            dB[1] = driveOffset(t + dt, driveY, omega, ramp) - driveOffset(t, driveY, omega, ramp);
        }
        else if (o.scenario == "path")
        {
            dB[0] = path.at(path.x, t + dt) - path.at(path.x, t);
            dB[1] = path.at(path.y, t + dt) - path.at(path.y, t);
        }
        c.Update(dB, dt);
        t += dt;
        steps++;

        if (!std::isfinite(c.R[0].F[N]) || !std::isfinite(c.R[1].F[N]) || std::abs(c.R[0].F[N]) > 100)
        {
            blown = true;
            break;
        }

        if (t >= nextOut - 1e-12 || t >= duration - 1e-12)
        {
            Metrics m = measure(c, rho, h, massInEnergy);
            writeRow(out, t, m);
            maxCerr = std::max(maxCerr, m.constraintErr);
            if (o.scenario == "static" || o.scenario == "mode" || (o.scenario == "release" && !released))
                maxDE = std::max(maxDE, std::abs(m.kinetic + m.potential - E0));
            while (nextOut <= t + 1e-12) nextOut += outDt;
        }
        if (frames && t >= nextFrame - 1e-12)
        {
            writeFrame(frames, t, c);
            while (nextFrame <= t + 1e-12) nextFrame += frameDt;
        }
    }

    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    if (out != stdout) std::fclose(out);
    if (frames) std::fclose(frames);

    std::string profile = o.str("profile", "");
    if (!profile.empty() && !blown) writeProfile(profile, c, h);

    std::fprintf(stderr, "%s: N=%d steps=%ld simulated=%.3f s wall=%.3f s (%.0f steps/s) max constraint err=%.3e max |E-E0|=%.3e%s\n",
                 o.scenario.c_str(), N, steps, t, wall, steps / std::max(wall, 1e-9), maxCerr, maxDE,
                 blown ? "  BLOWN UP" : "");
    return blown ? 2 : 0;
}
