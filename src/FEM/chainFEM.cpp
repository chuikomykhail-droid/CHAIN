#include "chainFEM.h"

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