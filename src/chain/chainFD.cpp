#include "chain.h"
#include "chainConstants.h"
#include <algorithm>
#include <array>
#include <cmath>
#include "solvers/DE2solver.h"

using namespace ChainConstants;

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
