/* Sekvencijalna verzija sa AoS rasporedom f[y][x][q], samo za poredjenje
 * rasporeda podataka. Isti algoritam i isti granicni uslovi. */
#include "lbm.h"
#include <stdio.h>
#include <stdlib.h>

#define AT(f, y, x, q) (f)[((size_t)(y) * nx + (x)) * Q + (q)]

int main(int argc, char **argv) {
    params_t p = parse_args(argc, argv);
    p.kernel = "aos";
    grid_t g;                      /* geometrija i pocetni uslov */
    grid_alloc(&g, &p, 0, p.ny);
    for (int y = 0; y < g.rows + 2; y++) grid_init_row(&g, y);
    const int nx = p.nx, rows = p.ny;
    size_t n = (size_t)(rows + 2) * nx * Q;
    double *a = aligned_alloc(64, (n * 8 + 63) / 64 * 64);
    double *b = aligned_alloc(64, (n * 8 + 63) / 64 * 64);
    if (!a || !b) { perror("malloc"); return 1; }
    for (int y = 0; y < rows + 2; y++)
        for (int x = 0; x < nx; x++)
            for (int q = 0; q < Q; q++)
                AT(a, y, x, q) = AT(b, y, x, q) = row(&g, g.f[0], y, q)[x];

    const double om = p.omega, keep = 1 - om;
    double t = now();
    for (int s = 0; s < p.steps; s++) {
        for (int y = 1; y <= rows; y++)
            for (int x = 0; x < nx; x++) {
                double f[Q], rho, ux, uy;
                for (int q = 0; q < Q; q++) {
                    int xs = x - CX[q];
                    f[q] = xs >= 0 && xs < nx ? AT(a, y - CY[q], xs, q) : 0.0;
                }
                if (x >= g.s0[y] && x < g.s1[y]) {
                    for (int q = 0; q < Q; q++) AT(b, y, x, OPP[q]) = f[q];
                    continue;
                }
                double h = 0.5 * (f[3] - f[6]);
                if (x == 0) {
                    ux = g.uin[y]; uy = 0;
                    rho = (f[0] + f[3] + f[6] + 2 * (f[2] + f[5] + f[7])) / (1 - ux);
                    f[1] = f[2] + 2.0 / 3.0 * rho * ux;
                    f[4] = f[7] - h + rho * ux / 6;
                    f[8] = f[5] + h + rho * ux / 6;
                } else if (x == nx - 1) {
                    rho = 1; uy = 0;
                    ux = f[0] + f[3] + f[6] + 2 * (f[1] + f[4] + f[8]) - 1;
                    f[2] = f[1] - 2.0 / 3.0 * ux;
                    f[7] = f[4] + h - ux / 6;
                    f[5] = f[8] - h - ux / 6;
                } else {
                    rho = f[0] + f[1] + f[2] + f[3] + f[4] + f[5] + f[6] + f[7] + f[8];
                    double inv = 1 / rho;
                    ux = (f[1] - f[2] + f[4] - f[5] - f[7] + f[8]) * inv;
                    uy = (f[3] + f[4] + f[5] - f[6] - f[7] - f[8]) * inv;
                }
                double base = 1 - 1.5 * (ux * ux + uy * uy);
                double r1 = om * W1 * rho, r2 = om * W2 * rho;
                double c = ux + uy, d = uy - ux;
                double ex = r1 * (base + 4.5 * ux * ux), dx = r1 * 3 * ux;
                double ey = r1 * (base + 4.5 * uy * uy), dy = r1 * 3 * uy;
                double ec = r2 * (base + 4.5 * c * c), dc = r2 * 3 * c;
                double ed = r2 * (base + 4.5 * d * d), dd = r2 * 3 * d;
                double *o = &AT(b, y, x, 0);
                o[0] = keep * f[0] + om * W0 * rho * base;
                o[1] = keep * f[1] + (ex + dx);
                o[2] = keep * f[2] + (ex - dx);
                o[3] = keep * f[3] + (ey + dy);
                o[6] = keep * f[6] + (ey - dy);
                o[4] = keep * f[4] + (ec + dc);
                o[7] = keep * f[7] + (ec - dc);
                o[5] = keep * f[5] + (ed + dd);
                o[8] = keep * f[8] + (ed - dd);
            }
        double *tmp = a; a = b; b = tmp;
    }
    t = now() - t;

    for (int y = 1; y <= rows; y++)
        for (int x = 0; x < nx; x++)
            for (int q = 0; q < Q; q++) row(&g, g.f[0], y, q)[x] = AT(a, y, x, q);
    report("aos", &p, 1, 1, t, fluid_mass(&g, g.f[0]));
    if (p.out) write_fields(&g, g.f[0], p.out);
    free(a); free(b); grid_free(&g);
    return 0;
}
