#pragma once
#include <Eigen/Dense>

using Vec2 = Eigen::Vector2d;
using Vec4 = Eigen::Vector4d;
using Mat4 = Eigen::Matrix4d;
using Mat5 = Eigen::Matrix<double, 5, 5>;
using Vec5 = Eigen::Matrix<double, 5, 1>;

struct Material { double ro, g, gamma, nu; };

namespace ChainElement
{
    Mat4 massMatrix(double ro, double l);
    Mat4 geometricStifness(double T, double l);
    Vec4 internalForce(const Vec2& r1, const Vec2& r2, double T, double l);

    double constraint(const Vec2& r1, const Vec2& r2, double l);
    Vec4 constraintGradient(const Vec2& r1, const Vec2& r2, double l);

    Mat4 dragMatrix(double gamma, double l);
    Mat4 viscosityMatrix(double nu, double ro, double l);

    Mat5 elementJacobian (const Vec2& r1, const Vec2& r2, double T, double l,  
                        const Material& m, double da_dr, double dv_dr);
     Vec5 elementResidual(const Vec2& r1, const Vec2& r2, double T, double l,
                     const Material& m, const Vec2& a1, const Vec2& a2,
                    const Vec2& v1, const Vec2& v2);
}