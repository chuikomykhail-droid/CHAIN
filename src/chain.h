#pragma once
#include <vector>
#include "gridFunction.h"

class Chain
{
public:
    // Положение нити: X.F[i], Y.F[i] — координаты точки с параметром l_i = i*h.
    // X.F[0], Y.F[0] — точка A, X.F[N], Y.F[N] — точка B.
    GridFunction X, Y;

    // gamma — сопротивление воздуха (<0), nu — вязкость вдоль нити,
    // p, q — коэффициенты стабилизации Баумгарта.
    Chain(double Length, int N, double A[2], double B[2], double M,
          double gamma = -2, double nu = 0.005, double p = 20, double q = 10);

    Chain(double Length, int N, double A[2], double M, int mode, double amplitude,
          double gamma = -2, double nu = 0.005, double p = 20, double q = 10);

    // Шаг по времени dt; dB — сдвиг точки B за этот шаг.
    void Update(double dB[2], double dt);

    // Наибольший устойчивый шаг по времени для явной схемы (с запасом cfl < 1):
    //   волны:    c*dt/h <= cfl,  c = sqrt(max|T| / rho) — скорость поперечных волн;
    //   вязкость: nu*dt/h^2 <= cfl/2.
    // max|T| берётся с последнего шага (до первого шага — из цепной линии).
    double StableDt(double cfl = 0.5) const;

private:
    std::vector<double> L;
    GridFunction Xt, Yt;

    int N;
    double h;
    double M, Length;
    double gamma, nu, p, q;
    double Tmax = 0;   // max|T| по нити на последнем шаге
    bool freeEnd = false;

    void SetParameters(double Length, int N, double M, double gamma, double nu, double p, double q);
    void CalculateHanging(double A[2], int mode, double amplitude);

    /*
    Заполняет X, Y цепной линией длины Length через A и B
    по равномерной сетке по длине дуги: l_i = i*h, h = Length/N.
    Требуется A[0] != B[0] и Length > |AB|.

    Цепная линия y = a*cosh((x - x0)/a) + c.
    По длине дуги s от нижней точки: x(s) = x0 + a*asinh(s/a),  y(s) = c + sqrt(a^2 + s^2).
    */
    void CalculateCatenary(double Length, double A[2], double B[2]);
};
