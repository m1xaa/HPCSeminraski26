/* OpenMP verzija: redovi mreze se dele na niti.
 * Broj niti: OMP_NUM_THREADS, rasporedjivanje: OMP_SCHEDULE. */
#include "lbm.h"
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
    params_t p = parse_args(argc, argv);
    kernel_fn k = select_kernel(p.kernel);
    grid_t g;
    grid_alloc(&g, &p, 0, p.ny);
    /* svaka nit prva dodiruje redove koje ce obradjivati */
    #pragma omp parallel for schedule(static)
    for (int y = 0; y < g.rows + 2; y++) grid_init_row(&g, y);

    FILE *ff = NULL;
    if (p.forces) {
        if (!(ff = fopen(p.forces, "w"))) { perror(p.forces); return 1; }
        fprintf(ff, "korak,cd,cl\n");
    }
    double um = 2.0 / 3.0 * p.umax, scale = 2.0 / (um * um * p.d);

    double t = now();
    #pragma omp parallel
    for (int s = 0; s < p.steps; s++) {      /* jedan paralelni region za sve korake */
        double *src = g.f[s & 1], *dst = g.f[!(s & 1)];
        #pragma omp for schedule(runtime)    /* barijera na kraju razdvaja korake */
        for (int y = 1; y <= g.rows; y++)
            step_row(&g, src, dst, y, p.omega, k);
        if (ff && s % p.every == 0) {
            #pragma omp single
            {
                double fx, fy;
                cylinder_force(&g, dst, &p, &fx, &fy);
                fprintf(ff, "%d,%.8f,%.8f\n", s, fx * scale, fy * scale);
            }
        }
    }
    t = now() - t;

    double *f = g.f[p.steps & 1];
    report("omp", &p, 1, omp_get_max_threads(), t, fluid_mass(&g, f));
    if (ff) fclose(ff);
    if (p.out) write_fields(&g, f, p.out);
    grid_free(&g);
    return 0;
}
