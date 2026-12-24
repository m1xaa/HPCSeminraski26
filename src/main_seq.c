/* Sekvencijalna verzija (uz izbor SIMD jezgra opcijom --kernel). */
#include "lbm.h"
#include <stdio.h>

int main(int argc, char **argv) {
    params_t p = parse_args(argc, argv);
    kernel_fn k = select_kernel(p.kernel);
    grid_t g;
    grid_alloc(&g, &p, 0, p.ny);
    for (int y = 0; y < g.rows + 2; y++) grid_init_row(&g, y);

    double t = now();
    for (int s = 0; s < p.steps; s++)
        for (int y = 1; y <= g.rows; y++)
            step_row(&g, g.f[s & 1], g.f[!(s & 1)], y, p.omega, k);
    t = now() - t;

    double *f = g.f[p.steps & 1];
    report("seq", &p, 1, 1, t, fluid_mass(&g, f));
    if (p.out) write_fields(&g, f, p.out);
    grid_free(&g);
    return 0;
}
