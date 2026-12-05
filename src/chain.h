#pragma once
#include <vector>
#include "gridFunction.h"

// gamma — сопротивление воздуха (<0), nu — вязкость вдоль нити,
// p, q — коэффициенты стабилизации Баумгарта.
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
    // Положение нити: X.F[i], Y.F[i] — координаты точки с параметром l_i = i*h.
    // X.F[0], Y.F[0] — точка A, X.F[N], Y.F[N] — точка B.
    GridFunction X, Y;

    Chain(double Length, int N, double M, ChainParams params = {});

    /*
    Заполняет X, Y цепной линией длины Length через A и B
    по равномерной сетке по длине дуги: l_i = i*h, h = Length/N.
    Требуется A[0] != B[0] и Length > |AB|.

    Цепная линия y = a*cosh((x - x0)/a) + c.
    По длине дуги s от нижней точки: x(s) = x0 + a*asinh(s/a),  y(s) = c + sqrt(a^2 + s^2).
    */
    void SetCatenary(const double A[2], const double B[2]);
    void SetHangingMode(const double A[2], int mode, double amplitude);
    void SetShape(const std::vector<double>& xs, const std::vector<double>& ys);

    void SetFreeEnd(bool free);
    void SetEndMass(double m);

    // Шаг по времени dt; dB — сдвиг точки B за этот шаг.
    void Update(double dB[2], double dt);

    // Наибольший устойчивый шаг по времени для явной схемы (с запасом cfl < 1):
    //   волны:    c*dt/h <= cfl,  c = sqrt(max|T| / rho) — скорость поперечных волн;
    //   вязкость: nu*dt/h^2 <= cfl/2.
    // max|T| берётся с последнего шага (до первого шага — из начальной формы).
    double StableDt(double cfl = 0.5) const;

    const std::vector<double>& Tension() const { return T; }
    const GridFunction& Vx() const { return Xt; }
    const GridFunction& Vy() const { return Yt; }

private:
    std::vector<double> L;
    GridFunction Xt, Yt;
    std::vector<double> T;

    int N;
    double h;
    double M, Length;
    double gamma, nu, p, q;
    bool viscousTension;
    double Tmax = 0;   // max|T| по нити на последнем шаге
    bool freeEnd = false;
    double endMass = 0;

    void SolveTension(double axN, double ayN);
};
