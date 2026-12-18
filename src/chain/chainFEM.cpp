#include "chain.h"
#include "chainConstants.h"
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include "FEM/chainSolver.h"

using namespace ChainConstants;

static std::vector<Vec2> NodesToVec(const std::array<GridFunction, 3>& R)
{
    std::vector<Vec2> r(R[0].F.size());
    for (size_t i = 0; i < r.size(); ++i)
        r[i] = Vec2(R[0].F[i], R[up].F[i]);
    return r;
}

static void VecToNodes(const std::vector<Vec2>& r, std::array<GridFunction, 3>& R)
{
    for (size_t i = 0; i < r.size(); ++i)
    {
        R[0].F[i]  = r[i][0];
        R[up].F[i] = r[i][1];
    }
    R[0].CalculateDerivatives();   
    R[up].CalculateDerivatives();
}

void  Chain::ConvertTL()
{
    T[0] = Te[0];
    T[N] = Te[N-1];
    for (int i = 1; i < N; ++i)
        T[i] = 0.5 * (Te[i-1] + Te[i]);
    Tmax = *std::max_element(T.begin(), T.end());
}

void Chain::RelaxFEM()
{
    Le.assign(N, h);
    Te.assign(N, 0.5 * M * g);

    Material m{M / Length, g, gamma, nu};

    std::vector<Vec2> r = NodesToVec(R);
    if (!ChainFEM::solveStatic(r, Te, Le, m))
        std :: cout << "FFFF static";

    VecToNodes(r, R);

    ConvertTL();
}

void Chain :: UpdateFEM(const double dB[3], double dt, int depth)
{
    Material m{M / Length, g, gamma, nu};

    std :: vector<Vec2> r = NodesToVec(R);
    std :: vector<Vec2> r_old = r;
    std :: vector<Vec2> v_old = NodesToVec(Rt);

    for (int n =0; n<N+1; ++n)
    {
        r[n]+= v_old[n] * dt;
    }

    std :: vector<Vec2> r_iner_forecast = r;
    r[N] = r_old[N] + Vec2(dB[0], dB[up]);

    std::vector<double> Te_old = Te;

    if (!ChainFEM :: solve(r, r_iner_forecast, Te, Le, m, 1/(dt*dt), 1/dt, r_old))
    {
        //std :: cout << "FFFF dynamic";
        if (depth < 8)
        {
            Te = Te_old;
            double half[3] = {dB[0]/2, dB[1]/2, dB[2]/2};
            UpdateFEM(half, dt/2, depth+1);
            UpdateFEM(half, dt/2, depth+1);
            return;
        }
        std :: cout << "FFFF dynamic";
    }

    std :: vector<Vec2> v (N+1);
    for (int n =0; n<N+1; ++n)
    {
        v[n] = (r[n]-r_old[n]) / dt;
    }

    VecToNodes(r,R);
    VecToNodes(v,Rt);

    ConvertTL();
}
