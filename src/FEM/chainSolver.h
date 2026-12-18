#pragma once

#include <vector>
#include <Eigen/Dense>
#include "solvers/Tridiagonals.h"
#include "chainElement.h"


namespace ChainFEM
{
    inline constexpr double eps = 1e-10;
    inline constexpr int maxIterations = 50;

    struct System
    { 
        std::vector<Mat3> A, B, C; 
        std::vector<Vec3> F; 
    };

   System assemble(const std::vector<Vec2>& r, const std::vector<double>& T,
                const std::vector<double>& L, double ro, double g,
                const std::vector<Vec2>& a, double da_dr, 
                double gamma, double nu, double dv_dr, const std::vector<Vec2>& v);

    bool solveStatic(std::vector<Vec2>& r, std::vector<double>& T,
                     const std::vector<double>& L, double ro, double g);

    bool solve (std::vector<Vec2>& r, const std::vector<Vec2>& r_iner_forecast,  std::vector<double>& T,
                const std::vector<double>& L, double ro, double g, double da_dr, 
                double gamma, double nu, double dv_dr, const std::vector<Vec2>& r_old);

}