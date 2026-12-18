#include "chainSolver.h"
#include <cmath>

using namespace ChainFEM;

ChainFEM :: System  ChainFEM :: assemble(const std::vector<Vec2>& r, const std::vector<double>& T,
                const std::vector<double>& L, double ro, double g,
                const std::vector<Vec2>& a, double da_dr)
{
    size_t N = T.size();
    
    std::vector<Mat3> A, B, C;
    std::vector<Vec3> F;

    A.resize(N, Mat3 :: Zero()); 
    B.resize(N, Mat3 :: Zero()); 
    C.resize(N, Mat3 :: Zero());
    F.resize(N, Vec3 :: Zero());
   
    for (size_t n = 0; n < N; ++n)
    {
        Mat5 J = ChainElement :: elementJacobian(r[n], r[n+1], T[n], L[n], ro, da_dr);
        Vec5 eF = ChainElement :: elementResidual(r[n], r[n+1], T[n], L[n], ro, g, a[n], a[n+1]);

        B[n] += J.block<3,3>(2,2);
        F[n] -= eF.tail(3);

        if (n == 0) continue;

        B[n-1].block<2,2>(1,1) += J.block<2,2>(0,0);
        C[n-1].block<2,3>(1,0) += J.block<2,3>(0,2);
        A[n].block<3,2>(0,1) += J.block<3,2>(2,0);
        
        F[n-1].tail(2) -= eF.head(2);
    }

    A[N-1].block<2,3>(1,0) << 0,0,0,0,0,0;
    B[N-1].block<2,3>(1,0) << 0,1,0,0,0,1;
    F[N-1].tail(2) << 0,0;

    return System{A,B,C,F};
}

static double norm (const std::vector<Vec3>& V)
{
    double n2=0;
    for (auto &v : V)
    {
        n2 += v.squaredNorm();
    }

    return std::sqrt(n2);
} 

bool ChainFEM :: solveStatic(std::vector<Vec2>& r, std::vector<double>& T,
                     const std::vector<double>& L, double ro, double g)
{
    size_t N = T.size();

    std::vector<Vec2> a(N+1, Vec2 :: Zero());

    for (int i =0; i<ChainFEM :: maxIterations; ++i)
    {
        System S = assemble(r, T, L, ro, g, a, 0);
        std::vector<Vec3> delta = solve_tridiagonals_blocks(S.A, std::move(S.B), S.C, std::move(S.F));

        for (size_t n =0; n < N; ++n)
        {
            T[n] += delta[n][0];
            r[n+1] += delta[n].tail(2);
        }

        if (norm(delta) < ChainFEM :: eps)
                return true;
    }   
    
    return false;
}


bool ChainFEM :: solve (std::vector<Vec2>& r, const std::vector<Vec2>& r_iner_forecast,  std::vector<double>& T,
                const std::vector<double>& L, double ro, double g, double da_dr)
{
    size_t N = T.size();

    std::vector<Vec2> a(N+1, Vec2 :: Zero());

    for (int i =0; i<ChainFEM :: maxIterations; ++i)
    {
        for (size_t n = 0; n<N+1; ++n)
        {
            a[n] = (r[n]-r_iner_forecast[n]) * da_dr;
        }
        
        System S = assemble(r, T, L, ro, g, a, da_dr);
        std::vector<Vec3> delta = solve_tridiagonals_blocks(S.A, std::move(S.B), S.C, std::move(S.F));

        for (size_t n =0; n < N; ++n)
        {
            T[n] += delta[n][0];
            r[n+1] += delta[n].tail(2);
        }

        if (norm(delta) < ChainFEM :: eps)
                return true;
    }   
    
    return false;
}