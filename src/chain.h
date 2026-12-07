#pragma once
#include <array>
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
    // Положение нити: R[0].F[i], R[1].F[i], R[2].F[i] — координаты x, y, z точки с параметром l_i = i*h.
    // Ось y вертикальна (сила тяжести вдоль -y). Индекс 0 — точка A, индекс N — точка B.
    std::array<GridFunction, 3> R;

    Chain(double Length, int N, double M, ChainParams params = {});

    /*
    Заполняет X, Y цепной линией длины Length через A и B
    по равномерной сетке по длине дуги: l_i = i*h, h = Length/N.
    Линия лежит в вертикальной плоскости через A и B.
    Требуется ненулевое горизонтальное расстояние между A и B и Length > |AB|.

    Цепная линия y = a*cosh((x - x0)/a) + c.
    По длине дуги s от нижней точки: x(s) = x0 + a*asinh(s/a),  y(s) = c + sqrt(a^2 + s^2).
    */
    void SetCatenary(const double A[3], const double B[3]);
    void SetHangingMode(const double A[3], int mode, double amplitude);
    void SetShape(const std::vector<double>& xs, const std::vector<double>& ys,
                  const std::vector<double>& zs);

    void SetFreeEnd(bool free);
    void SetEndMass(double m);

    // Шаг по времени dt; dB — сдвиг точки B за этот шаг.
    void Update(const double dB[3], double dt);

    // Наибольший устойчивый шаг по времени для явной схемы (с запасом cfl < 1):
    //   волны:    c*dt/h <= cfl,  c = sqrt(max|T| / rho) — скорость поперечных волн;
    //   вязкость: nu*dt/h^2 <= cfl/2.
    // max|T| берётся с последнего шага (до первого шага — из начальной формы).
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
    double Tmax = 0;   // max|T| по нити на последнем шаге
    bool freeEnd = false;
    double endMass = 0;

    void SolveTension(const double aN[3]);
};
