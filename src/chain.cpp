#include "chain.h"
#include <algorithm>
#include <cmath>
#include <array>
#include <limits>
#include <stdexcept>
#include "DE2solver.h"
#include <iostream>>

namespace {
    constexpr double g = 9.807;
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
    h = Length / N;
    L.resize(N+1);
    for (int i=0; i<N+1; i++)
    {
        L[i]=i*h;
    }

    Xt = GridFunction(L, std::vector<double>(N+1, 0.0), N, 1);
    Yt = GridFunction(L, std::vector<double>(N+1, 0.0), N, 1);
}

void Chain::SetShape(const std::vector<double>& xs, const std::vector<double>& ys)
{
    if ((int)xs.size() != N+1 || (int)ys.size() != N+1)
        throw std::invalid_argument("Chain::SetShape: xs and ys must have N+1 points");

    X = GridFunction(L, xs, N, 2);
    Y = GridFunction(L, ys, N, 2);
    Xt = GridFunction(L, std::vector<double>(N+1, 0.0), N, 1);
    Yt = GridFunction(L, std::vector<double>(N+1, 0.0), N, 1);

    SolveTension(0, 0);
}

void Chain::SetFreeEnd(bool free)
{
    freeEnd = free;
    endMass = 0;
    if (!X.F.empty()) SolveTension(0, 0);
}

void Chain::SetEndMass(double m)
{
    freeEnd = true;
    endMass = std::max(m, 0.0);
    if (!X.F.empty()) SolveTension(0, 0);
}

void Chain::SetHangingMode(const double A[2], int mode, double amplitude)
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
    std::vector<double> xs(N+1), ys(N+1);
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

    SetShape(xs, ys);
}

void Chain::SetCatenary(const double A[2], const double B[2])
{
    bool swapped = B[0] < A[0];
    double x1 = swapped ? B[0] : A[0], y1 = swapped ? B[1] : A[1];
    double x2 = swapped ? A[0] : B[0], y2 = swapped ? A[1] : B[1];

    double dx = x2 - x1, dy = y2 - y1;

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

    double x0 = 0.5 * (x1 + x2) - a * std::atanh(dy / Length);
    double c  = y1 - a * std::cosh((x1 - x0) / a);

    double s1 = a * std::sinh((x1 - x0) / a);

    std::vector<double> xs(N+1), ys(N+1);
    for (int i = 0; i <= N; i++)
    {
        double s = s1 + i * h;
        xs[i] = x0 + a * std::asinh(s / a);
        ys[i] = c + std::sqrt(a*a + s*s);
    }

    if (swapped)
    {
        std::reverse(xs.begin(), xs.end());
        std::reverse(ys.begin(), ys.end());
    }

    SetShape(xs, ys);
}

double Chain::StableDt(double cfl) const
{
    double dt = std::numeric_limits<double>::infinity();
    if (Tmax > 0) dt = cfl*h/std::sqrt(Tmax/(M/Length));
    if (nu > 0)   dt = std::min(dt, cfl*h*h/(2*nu));
    return dt;
}

void Chain::SolveTension(double axN, double ayN)
{
    std::array<std::vector<double>, 4> Cfs;

    for (int i = 0; i<4; i++)
    {
        Cfs[i].resize(N+1);
    }

    std::vector<double> Xlll, Ylll;
    if (nu > 0 && viscousTension)
    {
        Xlll = GridFunction::Derivative(Xt.F, h, 3);
        Ylll = GridFunction::Derivative(Yt.F, h, 3);
    }

    for (int i= 0; i<N+1; i++)
    {
        Cfs[2][i]=pow(X.D1[i],2) + pow(Y.D1[i],2);
        Cfs[1][i]=0;
        Cfs[0][i]=-(pow(X.D2[i], 2) + pow(Y.D2[i], 2));
        Cfs[3][i]=(M/Length)*((pow(Xt.D1[i],2) + pow(Yt.D1[i],2))+(q*q/2)*(pow(X.D1[i], 2) + pow(Y.D1[i],2)-1) + p*(X.D1[i]*Xt.D1[i]+Y.D1[i]*Yt.D1[i])) + (gamma)*(X.D1[i]*Xt.D1[i]+Y.D1[i]*Yt.D1[i]);
        if (nu > 0 && viscousTension) Cfs[3][i] += (M/Length)*nu*(X.D1[i]*Xlll[i] + Y.D1[i]*Ylll[i]);
    }

    double BC0[3] = {0, 1, (M/Length)*g*Y.D1[0]};
    double BCN[3] = {0, 1, (M/Length)*(g*Y.D1[N]+axN*X.D1[N]+ayN*Y.D1[N])-gamma*(X.D1[N]*Xt.F[N]+Y.D1[N]*Yt.F[N])};
    if (freeEnd && endMass > 0)
    {
        BCN[0] = (M/Length)/endMass;
        BCN[1] = 1;
        BCN[2] = -gamma*(X.D1[N]*Xt.F[N]+Y.D1[N]*Yt.F[N]);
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

void Chain::Update(double dB[2], double dt)
{
    double vxN_old=Xt.F[N];
    double vyN_old=Yt.F[N];

    double vxN=dB[0]/dt;
    double vyN=dB[1]/dt;

    double axN = (vxN-vxN_old)/dt;
    double ayN = (vyN-vyN_old)/dt;

    // stable for nu*dt/(h*h) <= 1/2

    SolveTension(axN, ayN);
    std::vector<double> Tl = GridFunction::Derivative(T, h, 1);

    std::vector<double> Xt2(N+1);
    std::vector<double> Yt2(N+1);
    int last = (freeEnd && endMass == 0) ? N : N-1;
    for (int i =1; i <= last; i++)
    {
        Xt2[i]= (Length/M)*(T[i]*X.D2[i]+Tl[i]*X.D1[i] + gamma*Xt.F[i]);
        Yt2[i]=(Length/M)*(T[i]*Y.D2[i]+Tl[i]*Y.D1[i]+gamma*Yt.F[i])-g;
    }

    Xt2[0]=0;
    Yt2[0]=0;
    if (!freeEnd)
    {
        Xt2[N]=axN;
        Yt2[N]=ayN;
    }
    else if (endMass > 0)
    {
        Xt2[N]=-T[N]*X.D1[N]/endMass;
        Yt2[N]=-T[N]*Y.D1[N]/endMass-g;
    }

    std::vector<double> zeros(N+1, 0.0);

    Xt.Integrate(Xt2, zeros, dt, false);
    Yt.Integrate(Yt2, zeros, dt, false);

    std::vector<double> Xvisc(N+1, 0.0);
    std::vector<double> Yvisc(N+1, 0.0);
    for (int i = 1; i < N; i++)
    {
        Xvisc[i]=nu*(Xt.F[i+1]-2*Xt.F[i]+Xt.F[i-1])/(h*h);
        Yvisc[i]=nu*(Yt.F[i+1]-2*Yt.F[i]+Yt.F[i-1])/(h*h);
    }
    Xt.Integrate(Xvisc, zeros, dt, false);
    Yt.Integrate(Yvisc, zeros, dt, false);
    Xt.CalculateDerivatives();
    Yt.CalculateDerivatives();

    X.Integrate(Xt.F, zeros, dt);
    Y.Integrate(Yt.F, zeros, dt);
}
