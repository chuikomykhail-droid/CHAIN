#include "chain.h"
#include <algorithm>
#include <cmath>
#include <array>
#include <limits>
#include <stdexcept>
#include "chainConstants.h"

using namespace ChainConstants;

Chain::Chain(double Length, int N, double M, ChainParams params)
{
    this->gamma = params.gamma;
    this->nu = params.nu;
    this->p = params.p;
    this->q = params.q;
    this->viscousTension = params.viscousTension;
    this->N = N;
    this->M = M;
    this->Length = Length;
    this->method = params.method;
    h = Length / N;
    L.resize(N+1);
    for (int i=0; i<N+1; i++)
    {
        L[i]=i*h;
    }

    for (auto& v : Rt) v = GridFunction(L, std::vector<double>(N+1, 0.0), N, 1);
}

void Chain::SetShape(const std::vector<double>& xs, const std::vector<double>& ys,
                     const std::vector<double>& zs)
{
    const std::vector<double>* shape[3] = {&xs, &ys, &zs};
    for (auto s : shape)
        if ((int)s->size() != N+1)
            throw std::invalid_argument("Chain::SetShape: xs, ys and zs must have N+1 points");

    for (int k = 0; k < 3; k++)
    {
        R[k] = GridFunction(L, *shape[k], N, 2);
        Rt[k] = GridFunction(L, std::vector<double>(N+1, 0.0), N, 1);
    }

    double zero[3] = {0, 0, 0};
    SolveTension(zero);
}

void Chain::SetFreeEnd(bool free)
{
    freeEnd = free;
    endMass = 0;
    double zero[3] = {0, 0, 0};
    if (!R[0].F.empty()) SolveTension(zero);
}

void Chain::SetEndMass(double m)
{
    freeEnd = true;
    endMass = std::max(m, 0.0);
    double zero[3] = {0, 0, 0};
    if (!R[0].F.empty()) SolveTension(zero);
}

void Chain::SetHangingMode(const double A[3], int mode, double amplitude)
{
    constexpr double j0[] = {2.404825557695773, 5.520078110286311, 8.653727912911013,
                             11.79153443901428, 14.93091770848779};
    double k = j0[std::clamp(mode, 1, 5) - 1] / std::sqrt(Length);

    auto shape = [&](double l) 
    {
        return amplitude * std::cyl_bessel_j(0.0, k * std::sqrt(std::max(Length - l, 0.0)));
    };
    auto slope = [&](double l)
    {
        double z = std::max(Length - l, 0.0);
        if (k * std::sqrt(z) < 1e-12) return amplitude * k * k / 4;
        return amplitude * k * std::cyl_bessel_j(1.0, k * std::sqrt(z)) / (2 * std::sqrt(z));
    };

    constexpr int K = 64;
    std::vector<double> xs(N+1), ys(N+1), zs(N+1, A[2]);
    xs[0] = A[0];
    ys[0] = A[1];
    for (int i = 0; i < N; i++)
    {
        double dy = 0;
        for (int j = 0; j < K; j++)
        {
            double s = slope(L[i] + (j + 0.5) * h / K);
            dy -= std::sqrt(std::max(1 - s*s, 0.0)) * h / K;
        }
        xs[i+1] = A[0] + shape(L[i+1]);
        ys[i+1] = ys[i] + dy;
    }

    SetShape(xs, ys, zs);
}

void Chain::SetCatenary(const double A[3], const double B[3])
{
    double ex = B[0] - A[0], ez = B[2] - A[2];
    double dx = std::hypot(ex, ez);
    ex /= dx;
    ez /= dx;
    double dy = B[1] - A[1];

    double r = std::sqrt(Length*Length - dy*dy) / dx;
    double lo = 0, hi = 1;
    while (std::sinh(hi) / hi < r) hi *= 2;
    for (int it = 0; it < 200; it++)
    {
        double mid = 0.5 * (lo + hi);
        if (std::sinh(mid) / mid < r) lo = mid; else hi = mid;
    }
    double xi = 0.5 * (lo + hi);
    double a = dx / (2 * xi);

    double u0 = 0.5 * dx - a * std::atanh(dy / Length);
    double c  = A[1] - a * std::cosh(-u0 / a);

    double s1 = a * std::sinh(-u0 / a);

    std::vector<double> xs(N+1), ys(N+1), zs(N+1);
    for (int i = 0; i <= N; i++)
    {
        double s = s1 + i * h;
        double u = u0 + a * std::asinh(s / a);
        xs[i] = A[0] + ex * u;
        ys[i] = c + std::sqrt(a*a + s*s);
        zs[i] = A[2] + ez * u;
    }

    SetShape(xs, ys, zs);

    if (method == Method :: FEM)
        RelaxFEM();
}

double Chain::StableDt(double cfl) const
{
    double dt = std::numeric_limits<double>::infinity();
    if (Tmax > 0) dt = cfl*h/std::sqrt(Tmax/(M/Length));
    if (nu > 0)   dt = std::min(dt, cfl*h*h/(2*nu));
    return dt;
}

void Chain :: Update (const double dB[3], double dt)
{
    if (method == Method :: FiniteDifference)
        UpdateFD(dB, dt);
    else if (method == Method :: FEM)
        UpdateFEM(dB, dt);
}
