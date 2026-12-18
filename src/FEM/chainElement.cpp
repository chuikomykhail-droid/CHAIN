#include "chainElement.h"

Mat4 ChainElement::massMatrix (double ro, double l)
{
    Mat4 M;
    M << 2,  0, 1,  0,
      0,  2,  0, 1,
     1,  0,  2,  0,
      0, 1,  0, 2;
    return ro*l / 6 * M;
}

Mat4 ChainElement::geometricStifness (double T, double l)
{
    Mat4 M;
    M << 1,  0, -1,  0,
      0,  1,  0, -1,
     -1,  0,  1,  0,
      0, -1,  0,  1;
    return T / l * M;
}

Vec4 ChainElement::internalForce (const Vec2& r1, const Vec2& r2, double T, double l)
{
    return  -T/l *  Vec4 (r2[0]-r1[0], r2[1]-r1[1], r1[0]-r2[0], r1[1]-r2[1]);
}

double ChainElement :: constraint(const Vec2& r1, const Vec2& r2, double l)
{
    return ((r2-r1).squaredNorm() - l*l)/(2*l);
}

Vec4 ChainElement :: constraintGradient(const Vec2& r1, const Vec2& r2, double l) 
{
    return -1 / l * Vec4 (r2[0]-r1[0], r2[1]-r1[1], r1[0]-r2[0], r1[1]-r2[1]);
}

Mat4 ChainElement :: dragMatrix(double gamma, double l)
{
    Mat4 M;
    M << 2,  0, 1,  0,
      0,  2,  0, 1,
     1,  0,  2,  0,
      0, 1,  0, 2;
    return -gamma*l / 6 * M;
}

Mat4 ChainElement :: viscosityMatrix(double nu, double ro, double l)
{
     Mat4 M;
    M << 1,  0, -1,  0,
      0,  1,  0, -1,
     -1,  0,  1,  0,
      0, -1,  0,  1;
    return ro*nu / l * M;
}

 Mat5 ChainElement :: elementJacobian (const Vec2& r1, const Vec2& r2, double T, double l,  
                        double ro, double da_dr, double gamma, double nu, double dv_dr)
 {
    Mat5 J = Mat5 :: Zero();
    Mat4 M = massMatrix(ro, l) * da_dr;
    M += geometricStifness(T, l);
    M+= ( dragMatrix(gamma, l)+  viscosityMatrix(nu, ro, l) ) * dv_dr;

    J.block<2,2>(0,0) += M.block<2,2>(0,0);
    J.block<2,2>(0,3) += M.block<2,2>(0,2);
    J.block<2,2>(3,0) += M.block<2,2>(2,0);
    J.block<2,2>(3,3) += M.block<2,2>(2,2);
   
    // for (int i = 0; i<=2; i+=2)
    // {
    //     for (int j =0; j<=2; j+=2)
    //     {
    //         J.block<2,2>(i == 0 ? 0 : 3 , j == 0 ? 0 : 3) += M.block<2,2>(i,j);
    //     }
    // }

    Vec4 G = constraintGradient(r1, r2, l); 
    Vec5 G0G = Vec5 :: Zero();
    G0G.head<2>() = G.head<2>();
    G0G.tail<2>() = G.tail<2>(); 
    
    J.row(2) = G0G.transpose();
    J.col(2) = G0G;

    return J;
 }

Vec5 ChainElement :: elementResidual(const Vec2& r1, const Vec2& r2, double T, double l,
                     double ro, double g, const Vec2& a1, const Vec2& a2,
                    double gamma, double nu, const Vec2& v1, const Vec2& v2)
{
    Vec4 a, v;
    a << a1, a2;
    v << v1, v2;

    Vec4 F = Vec4 :: Zero();
    F[1] = F[3] = 0.5 * ro * g * l;
    F += ChainElement :: massMatrix(ro, l) * a;
    F += ChainElement :: internalForce(r1, r2, T, l);
    F += ( ChainElement :: dragMatrix(gamma, l)+ ChainElement :: viscosityMatrix(nu, ro, l) ) * v;

    Vec5 F0F = Vec5 :: Zero();
    F0F.head<2>( ) = F.head<2>();
    F0F.tail<2>() = F.tail<2>();
    F0F[2] = ChainElement :: constraint(r1, r2, l);

    return F0F;
}