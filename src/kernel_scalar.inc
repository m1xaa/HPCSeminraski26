/* Skalarno jezgro. Ukljucuje se dva puta: bez vektorizacije (kernel_scalar)
 * i sa automatskom vektorizacijom prevodioca (kernel_auto). */
#include "lbm.h"

void KERNEL(const grid_t *g, double *src, double *dst,
            int y, int xa, int xb, double omega) {
    /* prenos: ulazni nizovi su vec pomereni za -cx, -cy */
    const double *restrict i0 = row(g, src, y, 0);
    const double *restrict i1 = row(g, src, y, 1) - 1;
    const double *restrict i2 = row(g, src, y, 2) + 1;
    const double *restrict i3 = row(g, src, y - 1, 3);
    const double *restrict i4 = row(g, src, y - 1, 4) - 1;
    const double *restrict i5 = row(g, src, y - 1, 5) + 1;
    const double *restrict i6 = row(g, src, y + 1, 6);
    const double *restrict i7 = row(g, src, y + 1, 7) + 1;
    const double *restrict i8 = row(g, src, y + 1, 8) - 1;
    double *restrict o0 = row(g, dst, y, 0), *restrict o1 = row(g, dst, y, 1);
    double *restrict o2 = row(g, dst, y, 2), *restrict o3 = row(g, dst, y, 3);
    double *restrict o4 = row(g, dst, y, 4), *restrict o5 = row(g, dst, y, 5);
    double *restrict o6 = row(g, dst, y, 6), *restrict o7 = row(g, dst, y, 7);
    double *restrict o8 = row(g, dst, y, 8);
    const double keep = 1.0 - omega;

    PRAGMA
    for (int x = xa; x < xb; x++) {
        double f0 = i0[x], f1 = i1[x], f2 = i2[x], f3 = i3[x], f4 = i4[x];
        double f5 = i5[x], f6 = i6[x], f7 = i7[x], f8 = i8[x];
        /* makroskopske velicine */
        double rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8;
        double inv = 1.0 / rho;
        double ux = (f1 - f2 + f4 - f5 - f7 + f8) * inv;
        double uy = (f3 + f4 + f5 - f6 - f7 - f8) * inv;
        /* ravnoteza i relaksacija; suprotni smerovi dele parni deo */
        double base = 1.0 - 1.5 * (ux * ux + uy * uy);
        double r1 = omega * W1 * rho, r2 = omega * W2 * rho;
        double a = ux + uy, b = uy - ux;
        double ex = r1 * (base + 4.5 * ux * ux), dx = r1 * 3.0 * ux;
        double ey = r1 * (base + 4.5 * uy * uy), dy = r1 * 3.0 * uy;
        double ea = r2 * (base + 4.5 * a * a),   da = r2 * 3.0 * a;
        double eb = r2 * (base + 4.5 * b * b),   db = r2 * 3.0 * b;
        o0[x] = keep * f0 + omega * W0 * rho * base;
        o1[x] = keep * f1 + (ex + dx);
        o2[x] = keep * f2 + (ex - dx);
        o3[x] = keep * f3 + (ey + dy);
        o6[x] = keep * f6 + (ey - dy);
        o4[x] = keep * f4 + (ea + da);
        o7[x] = keep * f7 + (ea - da);
        o5[x] = keep * f5 + (eb + db);
        o8[x] = keep * f8 + (eb - db);
    }
}
