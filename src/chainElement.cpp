#include "chainElement.h"

Mat4 ChainElement::massMatrix (double ro, double l)
{
    Mat4 M;
    M << 2,  0, 1,  0,
      0,  2,  0, 1,
     1,  0,  2,  0,
      0, 1,  0, 2;
    return ro*l / 6 * M;
}

Mat4 ChainElement::geometricStifness (double T, double l)
{
    Mat4 M;
    M << 1,  0, -1,  0,
      0,  1,  0, -1,
     -1,  0,  1,  0,
      0, -1,  0,  1;
    return T / l * M;
}

Vec4 ChainElement::internalForce (const Vec2& r1, const Vec2& r2, double T, double l)
{
    return  -T/l *  Vec4 (r2[0]-r1[0], r2[1]-r1[1], r1[0]-r2[0], r1[1]-r2[1]);
}

double ChainElement :: constraint(const Vec2& r1, const Vec2& r2, double l)
{
    return ((r2-r1).squaredNorm() - l*l)/(2*l);
}

Vec4 ChainElement :: constraintGradient(const Vec2& r1, const Vec2& r2, double l) 
{
    return -1 / l * Vec4 (r2[0]-r1[0], r2[1]-r1[1], r1[0]-r2[0], r1[1]-r2[1]);
}