#include <iostream>
#include "DE2solver.h"
#include "plot.h"
#include "plotwindow.h"
#include "chain.h"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

void chainDemo(int N, double Mass, double Length);
void chainDemo2(int N, double Mass, double Length, double u, double k);
void chainDemo3(int N, double Mass, double Length, double u, double k);

int main() 
{
	constexpr int N = 400;

    chainDemo(N, 1.0, 2.0);
    //chainDemo2(N, 0.3, 2.0, 0.25, 5*std::numbers::pi);
    //chainDemo3(N, 1.0, 2.0, 0.3, 2*std::numbers::pi);

	return 0;
}

void chainDemo(int N, double Mass, double Length)
{
    constexpr int subframes = 32;
    constexpr double K=50; // sqrt(K)

    double A[2] = {0, 0};
    double B[2] = {1.2, 0.5};

    PlotWindow win("CHACHA", -0.5, 2.5, -1.5, 1.5);
    win.addPoint({A[0], A[1]});
    int Bp = win.addPoint({B[0], B[1]}, true);
    Point prevB = win.point(Bp);

    Chain chain(Length, N, A, B, Mass, -3.4);

    double v0[2]={0,0};
    double v[2]={0,0};
    double actualB0[2]={B[0], B[1]};
    double actualB[2]={B[0], B[1]};

    while (win.processEvents()) 
    {
        double dt = win.dt();
        if (dt > 0) 
        {                                  
            Point b = win.point(Bp);
    
            for (int i = 1; i<subframes+1; i++)
            {
                double ddt=i*dt/subframes;
                v[0]=exp(-K*ddt)*(v0[0]-K*(v0[0]+K*(actualB0[0]-b.x))*ddt);
                v[1]=exp(-K*ddt)*(v0[1]-K*(v0[1]+K*(actualB0[1]-b.y))*ddt);
                actualB[0] += v[0]*dt/subframes;
                actualB[1] += v[1]*dt/subframes;

                double dB[2] = {v[0]*ddt/i, v[1]*ddt/i};
                chain.Update(dB, std::min(dt/subframes, 1.0/30));

               
            }

            v0[0]=v[0];
            v0[1]=v[1];
            actualB0[0]=actualB[0];
            actualB0[1]=actualB[1];
        }

        win.setCurve(0, chain.X.F, chain.Y.F, 4.0f);
        win.render();
    }
}

// B движется по закону Bx = 1, By = u*cos(k*t)
void chainDemo2(int N, double Mass, double Length, double u, double k)
{
    constexpr int subframes = 32;

    double x0=1.6;
    double A[2] = {0, 0};
    double B[2] = {x0, u};

    PlotWindow win("CHACHA 2", -0.5, 2.5, -1.5, 1.5);
    win.addPoint({A[0], A[1]});
    int Bp = win.addPoint({B[0], B[1]});

    Chain chain(Length, N, A, B, Mass, -3.0);

    double t = 0;

    while (win.processEvents())
    {
        double dt = std::min(win.dt(), 1.0/30);
        if (dt > 0)
        {
            double sub = dt/subframes;
            for (int i = 0; i < subframes; i++)
            {
                double dB[2] = {0, u*(std::cos(k*(t+sub)) - std::cos(k*t))};
                chain.Update(dB, sub);
                t += sub;
            }
            win.setPoint(Bp, {x0, u*std::cos(k*t)});
        }

        win.setCurve(0, chain.X.F, chain.Y.F, 3.0f);
        win.render();
    }
}

// B движется по закону Bx = u*cos(k*t), By = 1
// (в начальный момент Bx = u, нужно u != 0 для цепной линии)
void chainDemo3(int N, double Mass, double Length, double u, double k)
{
    constexpr int subframes = 32;

    double A[2] = {0, 0};
    double B[2] = {u, 1};

    PlotWindow win("CHACHA 3", -1.5, 1.5, -1.5, 1.5);
    win.addPoint({A[0], A[1]});
    int Bp = win.addPoint({B[0], B[1]});

    Chain chain(Length, N, A, B, Mass);

    double t = 0;

    while (win.processEvents())
    {
        double dt = std::min(win.dt(), 1.0/30);
        if (dt > 0)
        {
            double sub = dt/subframes;
            for (int i = 0; i < subframes; i++)
            {
                double dB[2] = {u*(std::cos(k*(t+sub)) - std::cos(k*t)), 0};
                chain.Update(dB, sub);
                t += sub;
            }
            win.setPoint(Bp, {u*std::cos(k*t), 1});
        }

        win.setCurve(0, chain.X.F, chain.Y.F, 4.0f);
        win.render();
    }
}
