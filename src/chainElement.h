#pragma once
#include <Eigen/Dense>

using Vec2 = Eigen::Vector2d;
using Vec4 = Eigen::Vector4d;
using Mat4 = Eigen::Matrix4d;

namespace ChainElement
{
    Mat4 massMatrix(double ro, double l);
    Mat4 geometricStifness(double T, double l);
    Vec4 internalForce(const Vec2& r1, const Vec2& r2, double T, double l);

    double constraint(const Vec2& r1, const Vec2& r2, double l);
    Vec4 constraintGradient(const Vec2& r1, const Vec2& r2, double l);
}