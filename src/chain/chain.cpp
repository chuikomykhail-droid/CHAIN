#include "chain.h"
#include <algorithm>
#include <cmath>
#include <array>
#include <limits>
#include <stdexcept>
#include "solvers/DE2solver.h"
#include <iostream>>

namespace {
    constexpr double g = 9.807;
    constexpr int up = 1;
}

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
}

double Chain::StableDt(double cfl) const
{
    double dt = std::numeric_limits<double>::infinity();
    if (Tmax > 0) dt = cfl*h/std::sqrt(Tmax/(M/Length));
    if (nu > 0)   dt = std::min(dt, cfl*h*h/(2*nu));
    return dt;
}

void Chain::SolveTension(const double aN[3])
{
    std::array<std::vector<double>, 4> Cfs;

    for (int i = 0; i<4; i++)
    {
        Cfs[i].resize(N+1);
    }

    bool viscous = nu > 0 && viscousTension;
    std::array<std::vector<double>, 3> Rlll;
    if (viscous)
        for (int k = 0; k < 3; k++) Rlll[k] = GridFunction::Derivative(Rt[k].F, h, 3);

    for (int i= 0; i<N+1; i++)
    {
        double r1r1 = 0, r2r2 = 0, v1v1 = 0, r1v1 = 0, r1v3 = 0;
        for (int k = 0; k < 3; k++)
        {
            r1r1 += R[k].D1[i]*R[k].D1[i];
            r2r2 += R[k].D2[i]*R[k].D2[i];
            v1v1 += Rt[k].D1[i]*Rt[k].D1[i];
            r1v1 += R[k].D1[i]*Rt[k].D1[i];
            if (viscous) r1v3 += R[k].D1[i]*Rlll[k][i];
        }
        Cfs[2][i]=r1r1;
        Cfs[1][i]=0;
        Cfs[0][i]=-r2r2;
        Cfs[3][i]=(M/Length)*(v1v1+(q*q/2)*(r1r1-1) + p*r1v1) + (gamma)*r1v1;
        if (viscous) Cfs[3][i] += (M/Length)*nu*r1v3;
    }

    double rNvN = 0, rNaN = 0;
    for (int k = 0; k < 3; k++)
    {
        rNvN += R[k].D1[N]*Rt[k].F[N];
        rNaN += R[k].D1[N]*aN[k];
    }

    double BC0[3] = {0, 1, (M/Length)*g*R[up].D1[0]};
    double BCN[3] = {0, 1, (M/Length)*(g*R[up].D1[N]+rNaN)-gamma*rNvN};
    if (freeEnd && endMass > 0)
    {
        BCN[0] = (M/Length)/endMass;
        BCN[1] = 1;
        BCN[2] = -gamma*rNvN;
    }
    else if (freeEnd)
    {
        BCN[0] = 1;
        BCN[1] = 0;
        BCN[2] = 0;
    }

    T = solveDE2(N, h, BC0, BCN, Cfs);
    Tmax = 0;

    for (double Ti : T) Tmax = std::max(Tmax, std::abs(Ti));
}


void Chain::UpdateFD(const double dB[3], double dt)
{
    double aN[3];
    for (int k = 0; k < 3; k++)
    {
        double vN = dB[k]/dt;
        aN[k] = (vN-Rt[k].F[N])/dt;
    }

    // stable for nu*dt/(h*h) <= 1/2

    SolveTension(aN);
    std::vector<double> Tl = GridFunction::Derivative(T, h, 1);

    int last = (freeEnd && endMass == 0) ? N : N-1;
    std::vector<double> zeros(N+1, 0.0);

    for (int k = 0; k < 3; k++)
    {
        double gk = (k == up) ? g : 0;
        GridFunction& r = R[k];
        GridFunction& v = Rt[k];

        std::vector<double> acc(N+1, 0.0);
        for (int i =1; i <= last; i++)
        {
            acc[i]=(Length/M)*(T[i]*r.D2[i]+Tl[i]*r.D1[i]+gamma*v.F[i])-gk;
        }

        acc[0]=0;
        if (!freeEnd)
        {
            acc[N]=aN[k];
        }
        else if (endMass > 0)
        {
            acc[N]=-T[N]*r.D1[N]/endMass-gk;
        }

        v.Integrate(acc, zeros, dt, false);

        std::vector<double> visc(N+1, 0.0);
        for (int i = 1; i < N; i++)
        {
            visc[i]=nu*(v.F[i+1]-2*v.F[i]+v.F[i-1])/(h*h);
        }
        v.Integrate(visc, zeros, dt, false);
        v.CalculateDerivatives();

        r.Integrate(v.F, zeros, dt);
    }
}

void Chain :: UpdateFEM(const double dB[3], double dt)
{
    
}

void Chain :: Update (const double dB[3], double dt)
{
    if (method == Method :: FiniteDifference)
        UpdateFD(dB, dt);
    else if (method == Method :: FEM)
        UpdateFEM(dB, dt);
}
