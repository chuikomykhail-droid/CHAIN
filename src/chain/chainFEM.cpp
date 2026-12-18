#include "chain.h"
#include "chainConstants.h"
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
#include "FEM/chainSolver.h"

// FEM method: copying positions to and from the solver, statics, time step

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

void Chain::RelaxFEM()
{
    std::vector<double> lengths(N, h);            
    std::vector<double> tension(N, 0.5 * M * g); 

    std::vector<Vec2> r = NodesToVec(R);
    if (!ChainFEM::solveStatic(r, tension, lengths, M / Length, g))
        std :: cout << "FFFF";

    VecToNodes(r, R);
    Le = lengths;
    Te = tension;

    // Узловое T нужно Tension(), бенчу и StableDt: среднее двух соседних отрезков
    T[0] = Te[0];
    T[N] = Te[N-1];
    for (int i = 1; i < N; ++i)
        T[i] = 0.5 * (Te[i-1] + Te[i]);
    Tmax = *std::max_element(T.begin(), T.end());
}

void Chain :: UpdateFEM(const double dB[3], double dt)
{
    
}
