#pragma once
#include <vector>
#include <Eigen/Dense>

using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;

std::vector<double> solve_tridiagonals(const std::vector<double>& A, std::vector<double> B,
                                       const std::vector<double>& C, std::vector<double> F);

std::vector<Vec3> solve_tridiagonals_blocks(const std::vector<Mat3>& A, std::vector<Mat3> B,
                                       const std::vector<Mat3>& C, std::vector<Vec3> F);