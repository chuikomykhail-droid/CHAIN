#include <iostream>
#include "solvers/DE2solver.h"
#include "viewer/plot.h"
#include "viewer/plotwindow.h"
#include "chain/chain.h"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

void chainDemo(int N, double Mass, double Length);
void chainDemo2(int N, double Mass, double Length, double u, double k);
void chainDemo3(int N, double Mass, double Length, double u, double k);
void chainDemo4(int N, double Mass, double Length, int mode, double amplitude);
void chainDemo5(int N, double Mass, double Length, double Bx, double By, double releaseTime);
void chainDemo6(int N, double Mass, double Length, int width = 1000, int height = 600);

constexpr double maxFrameDt = 1.0/30;

int substeps(const Chain& chain, double frameDt, int minSub = 32, int maxSub = 2000)
{
    double n = std::ceil(frameDt / chain.StableDt());
    if (!(n < maxSub)) return maxSub;   // в т.ч. NaN
    return std::max(minSub, (int)n);
}

int main() 
{
	constexpr int N = 400;

    //chainDemo(N, 1.0, 2.0);
    chainDemo6(N, 1.0, 2.0, 1200, 800);
    //chainDemo4(N, 1.0, 2.0, 1, 0.3);
    //chainDemo5(N, 1.0, 2.0, 1.6, 0.0, 1.0);
    //chainDemo2(N, 0.3, 2.0, 0.25, 5*std::numbers::pi);
    //chainDemo3(N, 1.0, 2.0, 0.3, 2*std::numbers::pi);

	return 0;
}

void chainDemo(int N, double Mass, double Length)
{
    constexpr double K=50; // sqrt(K)

    double A[3] = {0, 0, 0};
    double B[3] = {1.2, 0.5, 0};

    PlotWindow win("CHACHA", -0.5, 2.5, -1.5, 1.5);
    win.addPoint({A[0], A[1]});
    int Bp = win.addPoint({B[0], B[1]}, true);
    Point prevB = win.point(Bp);

    Chain chain(Length, N, Mass, {.gamma = -3.4});
    chain.SetCatenary(A, B);

    double v0[2]={0,0};
    double v[2]={0,0};
    double actualB0[2]={B[0], B[1]};
    double actualB[2]={B[0], B[1]};

    while (win.processEvents()) 
    {
        double dt = std::min(win.dt(), maxFrameDt);
        if (dt > 0)
        {
            Point b = win.point(Bp);
            int n = substeps(chain, dt);
            double sub = dt/n;

            for (int i = 1; i<n+1; i++)
            {
                double ddt=i*sub;
                v[0]=exp(-K*ddt)*(v0[0]-K*(v0[0]+K*(actualB0[0]-b.x))*ddt);
                v[1]=exp(-K*ddt)*(v0[1]-K*(v0[1]+K*(actualB0[1]-b.y))*ddt);

                double dB[3] = {v[0]*sub, v[1]*sub, 0};
                actualB[0] += dB[0];
                actualB[1] += dB[1];
                chain.Update(dB, sub);
            }

            v0[0]=v[0];
            v0[1]=v[1];
            actualB0[0]=actualB[0];
            actualB0[1]=actualB[1];
        }

        win.setCurve(0, chain.R[0].F, chain.R[1].F, 4.0f);
        win.render();
    }
}

// Bx = 1, By = u*cos(k*t)
void chainDemo2(int N, double Mass, double Length, double u, double k)
{
    double x0=1.6;
    double A[3] = {0, 0, 0};
    double B[3] = {x0, u, 0};

    PlotWindow win("CHACHA 2", -0.5, 2.5, -1.5, 1.5);
    win.addPoint({A[0], A[1]});
    int Bp = win.addPoint({B[0], B[1]});

    Chain chain(Length, N, Mass, {.gamma = -3.0});
    chain.SetCatenary(A, B);

    double t = 0;

    while (win.processEvents())
    {
        double dt = std::min(win.dt(), maxFrameDt);
        if (dt > 0)
        {
            int n = substeps(chain, dt);
            double sub = dt/n;
            for (int i = 0; i < n; i++)
            {
                double dB[3] = {0, u*(std::cos(k*(t+sub)) - std::cos(k*t)), 0};
                chain.Update(dB, sub);
                t += sub;
            }
            win.setPoint(Bp, {x0, u*std::cos(k*t)});
        }

        win.setCurve(0, chain.R[0].F, chain.R[1].F, 3.0f);
        win.render();
    }
}

// Bx = u*cos(k*t), By = 1
void chainDemo3(int N, double Mass, double Length, double u, double k)
{
    double A[3] = {0, 0, 0};
    double B[3] = {u, 1, 0};

    PlotWindow win("CHACHA 3", -1.5, 1.5, -1.5, 1.5);
    win.addPoint({A[0], A[1]});
    int Bp = win.addPoint({B[0], B[1]});

    Chain chain(Length, N, Mass);
    chain.SetCatenary(A, B);

    double t = 0;

    while (win.processEvents())
    {
        double dt = std::min(win.dt(), maxFrameDt);
        if (dt > 0)
        {
            int n = substeps(chain, dt);
            double sub = dt/n;
            for (int i = 0; i < n; i++)
            {
                double dB[3] = {u*(std::cos(k*(t+sub)) - std::cos(k*t)), 0, 0};
                chain.Update(dB, sub);
                t += sub;
            }
            win.setPoint(Bp, {u*std::cos(k*t), 1});
        }

        win.setCurve(0, chain.R[0].F, chain.R[1].F, 4.0f);
        win.render();
    }
}

void chainDemo4(int N, double Mass, double Length, int mode, double amplitude)
{
    double A[3] = {0, 0, 0};

    PlotWindow win("CHACHA 4", -2.0, 2.0, -2.2, 0.2);
    win.addPoint({A[0], A[1]});

    Chain chain(Length, N, Mass, {.gamma = -0.05});
    chain.SetHangingMode(A, mode, amplitude);
    chain.SetFreeEnd(true);

    while (win.processEvents())
    {
        double dt = std::min(win.dt(), maxFrameDt);
        if (dt > 0)
        {
            int n = substeps(chain, dt);
            double sub = dt/n;
            for (int i = 0; i < n; i++)
            {
                double dB[3] = {0, 0, 0};
                chain.Update(dB, sub);
            }
        }

        win.setCurve(0, chain.R[0].F, chain.R[1].F, 4.0f);
        win.render();
    }
}

void chainDemo5(int N, double Mass, double Length, double Bx, double By, double releaseTime)
{
    double A[3] = {0, 0, 0};
    double B[3] = {Bx, By, 0};

    PlotWindow win("CHACHA 5", -2.2, 2.2, -2.3, 0.4);
    win.addPoint({A[0], A[1]});
    win.addPoint({B[0], B[1]});

    Chain chain(Length, N, Mass, {.gamma = -0.05});
    chain.SetCatenary(A, B);

    double t = 0;
    bool released = false;

    while (win.processEvents())
    {
        double dt = std::min(win.dt(), maxFrameDt);
        if (dt > 0)
        {
            if (!released && t >= releaseTime)
            {
                chain.SetFreeEnd(true);
                released = true;
            }

            int n = substeps(chain, dt);
            double sub = dt/n;
            for (int i = 0; i < n; i++)
            {
                double dB[3] = {0, 0, 0};
                chain.Update(dB, sub);
            }
            t += dt;
        }

        win.setCurve(0, chain.R[0].F, chain.R[1].F, 4.0f);
        win.render();
    }
}

void chainDemo6(int N, double Mass, double Length, int width, int height)
{
    constexpr double K=20;

    double A[3] = {0, 0, 0};
    double B[3] = {1.2, 0.5, 0};

    PlotWindow win("CHACHA", -0.5, 2.5, -1.5, 1.5, width, height);
    win.addPoint({A[0], A[1]});
    int Bp = win.addPoint({B[0], B[1]}, true);

    Chain chain(Length, N, Mass, {.gamma = -2.8, .nu=0.003, .method = Method :: FiniteDifference});
    chain.SetCatenary(A, B);

    double v0[2]={0,0};
    double v[2]={0,0};
    double actualB0[2]={B[0], B[1]};
    double actualB[2]={B[0], B[1]};
    double tau = 0;
    bool driving = false;

    while (win.processEvents())
    {
        double dt = std::min(win.dt(), maxFrameDt);
        if (dt > 0)
        {
            int n = substeps(chain, dt);
            double sub = dt/n;

            if (win.autoMotionActive())
            {
                if (!driving)
                {
                    driving = true;
                    tau = 0;
                }
                double a = win.autoAmplitude(), k = win.autoFrequency();
                for (int i = 0; i < n; i++)
                {
                    double dB[3] = {a*(std::cos(k*(tau+sub)) - std::cos(k*tau)), 0, 0};
                    actualB[0] += dB[0];
                    chain.Update(dB, sub);
                    tau += sub;
                }
                v[0] = -a*k*std::sin(k*tau);
                v[1] = 0;
                win.setPoint(Bp, {actualB[0], actualB[1]});
            }
            else
            {
                driving = false;
                Point b = win.point(Bp);
                for (int i = 1; i<n+1; i++)
                {
                    double ddt=i*sub;
                    v[0]=exp(-K*ddt)*(v0[0]-K*(v0[0]+K*(actualB0[0]-b.x))*ddt);
                    v[1]=exp(-K*ddt)*(v0[1]-K*(v0[1]+K*(actualB0[1]-b.y))*ddt);

                    double dB[3] = {v[0]*sub, v[1]*sub, 0};
                    actualB[0] += dB[0];
                    actualB[1] += dB[1];
                    chain.Update(dB, sub);
                }
            }

            v0[0]=v[0];
            v0[1]=v[1];
            actualB0[0]=actualB[0];
            actualB0[1]=actualB[1];
        }

        win.setCurve(0, chain.R[0].F, chain.R[1].F, 4.0f);
        win.render();
    }
}
