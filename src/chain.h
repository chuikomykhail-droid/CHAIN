#pragma once
#include <array>
#include <vector>
#include "gridFunction.h"

struct ChainParams
{
    double gamma = -2;
    double nu = 0.005;
    double p = 20;
    double q = 10;
    bool viscousTension = false;
};

class Chain
{
public:

    std::array<GridFunction, 3> R;

    Chain(double Length, int N, double M, ChainParams params = {});

    void SetCatenary(const double A[3], const double B[3]);
    void SetHangingMode(const double A[3], int mode, double amplitude);
    void SetShape(const std::vector<double>& xs, const std::vector<double>& ys,
                  const std::vector<double>& zs);

    void SetFreeEnd(bool free);
    void SetEndMass(double m);


    void Update(const double dB[3], double dt);

    double StableDt(double cfl = 0.5) const;

    const std::vector<double>& Tension() const { return T; }
    const GridFunction& V(int k) const { return Rt[k]; }

private:
    std::vector<double> L;
    std::array<GridFunction, 3> Rt;
    std::vector<double> T;

    int N;
    double h;
    double M, Length;
    double gamma, nu, p, q;
    bool viscousTension;
    double Tmax = 0;  
    bool freeEnd = false;
    double endMass = 0;

    void SolveTension(const double aN[3]);
};
