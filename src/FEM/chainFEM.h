#pragma once

#include <vector>
#include <Eigen/Dense>
#include "solvers/Tridiagonals.h"
#include "chainElement.h"

using Mat3 = Eigen :: Matrix3d;
using Vec3 = Eigen :: Vector3d;
using Vec2 = Eigen :: Vector2d;

namespace ChainFEM
{
    struct System { std::vector<Mat3> A, B, C; std::vector<Vec3> F; };

    System assemble(const std::vector<Vec2>& r, const std::vector<double>& T,
                    const std::vector<double>& L, double rho, double g);

    bool solveStatic(std::vector<Vec2>& r, std::vector<double>& T,
                     const std::vector<double>& L, double rho, double g);
}