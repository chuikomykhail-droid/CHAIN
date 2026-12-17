#pragma once
#include <Eigen/Dense>

using Vec2 = Eigen::Vector2d;
using Vec4 = Eigen::Vector4d;
using Mat4 = Eigen::Matrix4d;
using Mat5 = Eigen::Matrix<double, 5, 5>;
using Vec5 = Eigen::Matrix<double, 5, 1>;

namespace ChainElement
{
    Mat4 massMatrix(double ro, double l);
    Mat4 geometricStifness(double T, double l);
    Vec4 internalForce(const Vec2& r1, const Vec2& r2, double T, double l);

    double constraint(const Vec2& r1, const Vec2& r2, double l);
    Vec4 constraintGradient(const Vec2& r1, const Vec2& r2, double l);

    Mat5 elementJacobian (const Vec2& r1, const Vec2& r2, double T, double l,  double ro, double da_dr);
     Vec5 elementResidual(const Vec2& r1, const Vec2& r2, double T, double l,
                     double ro, double g, const Vec2& a1, const Vec2& a2);
}