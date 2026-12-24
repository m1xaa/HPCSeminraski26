#define _GNU_SOURCE
#include "lbm.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

params_t parse_args(int argc, char **argv) {
    params_t p = {.nx = 1024, .ny = 512, .steps = 100, .re = 100, .umax = 0.1,
                  .kernel = "scalar", .every = 20};
    for (int i = 1; i < argc; i++) {
        if (i + 1 >= argc) { fprintf(stderr, "Nedostaje vrednost za %s\n", argv[i]); exit(1); }
        const char *a = argv[i], *v = argv[++i];
        if      (!strcmp(a, "--nx")) p.nx = atoi(v);
        else if (!strcmp(a, "--ny")) p.ny = atoi(v);
        else if (!strcmp(a, "--steps")) p.steps = atoi(v);
        else if (!strcmp(a, "--re")) p.re = atof(v);
        else if (!strcmp(a, "--umax")) p.umax = atof(v);
        else if (!strcmp(a, "--kernel")) p.kernel = v;
        else if (!strcmp(a, "--out")) p.out = v;
        else if (!strcmp(a, "--forces")) p.forces = v;
        else if (!strcmp(a, "--every")) p.every = atoi(v);
        else { fprintf(stderr, "Nepoznata opcija %s\n", a); exit(1); }
    }
    if (p.nx < 16 || p.ny < 16 || p.steps < 0 || p.every < 1) {
        fprintf(stderr, "Neispravni parametri\n"); exit(1);
    }
    /* Geometrija po Schafer-Turek testu: visina kanala 4.1 D, krug u (2D, 2D).
     * Zidovi su redovi 0 i ny-1, a fizicka granica je na pola celije. */
    p.d = (p.ny - 2) / 4.1;
    p.xc = 2 * p.d;
    p.yc = 2 * p.d + 0.5;
    double nu = (2.0 / 3.0) * p.umax * p.d / p.re;   /* srednja brzina = 2/3 umax */
    p.omega = 1.0 / (3.0 * nu + 0.5);
    return p;
}

kernel_fn select_kernel(const char *n) {
    if (!strcmp(n, "scalar")) return kernel_scalar;
    if (!strcmp(n, "auto"))   return kernel_auto;
    if (!strcmp(n, "avx2"))   return kernel_avx2;
    if (!strcmp(n, "avx2u"))  return kernel_avx2u;
    if (!strcmp(n, "avx2nt")) return kernel_avx2nt;
    fprintf(stderr, "Nepoznat kernel %s\n", n);
    exit(1);
}

void grid_alloc(grid_t *g, const params_t *p, int y0, int rows) {
    g->nx = p->nx; g->rows = rows; g->y0 = y0;
    /* Poravnanje na 64 B, uz dopunu da nizovi razlicitih smerova
     * ne padaju u iste skupove L1 kesa (4K preklapanje). */
    g->rs = (((size_t)p->nx + 7) / 8) * 8;
    while (g->rs * 8 % 4096 != 448) g->rs += 8;
    size_t n = (size_t)(rows + 2) * Q * g->rs, off = 24;
    /* aligned_alloc ne dodiruje memoriju, pa vazi "first touch" */
    size_t bytes = ((2 * n + off) * sizeof(double) + 4095) / 4096 * 4096;
    g->raw = aligned_alloc(4096, bytes);
    g->uin = malloc((rows + 2) * sizeof(double));
    g->s0 = malloc((rows + 2) * sizeof(int));
    g->s1 = malloc((rows + 2) * sizeof(int));
    if (!g->raw || !g->uin || !g->s0 || !g->s1) { perror("malloc"); exit(1); }
    g->f[0] = g->raw;
    g->f[1] = g->f[0] + n + off;

    double h = p->ny - 2;
    for (int y = 0; y < rows + 2; y++) {
        int gy = y0 + y - 1;
        double yy = gy - 0.5;
        g->uin[y] = 4 * p->umax * yy * (h - yy) / (h * h);
        g->s0[y] = g->s1[y] = 0;
        if (gy <= 0 || gy >= p->ny - 1) {
            g->uin[y] = 0; g->s1[y] = p->nx;
        } else {
            double dy = gy - p->yc, r = p->d / 2, s = r * r - dy * dy;
            if (s >= 0) {
                g->s0[y] = (int)ceil(p->xc - sqrt(s));
                g->s1[y] = (int)floor(p->xc + sqrt(s)) + 1;
            }
        }
    }
}

void grid_free(grid_t *g) { free(g->raw); free(g->uin); free(g->s0); free(g->s1); }

static double feq(int q, double rho, double ux, double uy) {
    double cu = CX[q] * ux + CY[q] * uy;
    return W[q] * rho * (1 + 3 * cu + 4.5 * cu * cu - 1.5 * (ux * ux + uy * uy));
}

void grid_init_row(const grid_t *g, int y) {
    for (int b = 0; b < 2; b++)
        for (int q = 0; q < Q; q++) {
            double *r = row(g, g->f[b], y, q);
            for (int x = 0; x < g->nx; x++) {
                int solid = x >= g->s0[y] && x < g->s1[y];
                r[x] = feq(q, 1.0, solid ? 0.0 : g->uin[y], 0.0);
            }
        }
}

/* Ulaz (x = 0, zadata brzina) i izlaz (x = nx-1, rho = 1): Zou-He uslovi. */
static void open_boundary(const grid_t *g, double *src, double *dst, int y,
                          double omega, int outlet) {
    int x = outlet ? g->nx - 1 : 0;
    double f[Q];
    for (int q = 0; q < Q; q++) {
        int xs = x - CX[q];
        f[q] = (xs >= 0 && xs < g->nx) ? row(g, src, y - CY[q], q)[xs] : 0.0;
    }
    double rho, ux, t = 0.5 * (f[3] - f[6]);
    if (!outlet) {
        ux = g->uin[y];
        rho = (f[0] + f[3] + f[6] + 2 * (f[2] + f[5] + f[7])) / (1 - ux);
        f[1] = f[2] + 2.0 / 3.0 * rho * ux;
        f[4] = f[7] - t + rho * ux / 6;
        f[8] = f[5] + t + rho * ux / 6;
    } else {
        rho = 1.0;
        ux = f[0] + f[3] + f[6] + 2 * (f[1] + f[4] + f[8]) - 1;
        f[2] = f[1] - 2.0 / 3.0 * rho * ux;
        f[7] = f[4] + t - rho * ux / 6;
        f[5] = f[8] - t - rho * ux / 6;
    }
    for (int q = 0; q < Q; q++)
        row(g, dst, y, q)[x] = f[q] + omega * (feq(q, rho, ux, 0) - f[q]);
}

/* Cvrsta celija vraca cestice u smeru iz kog su dosle (bounce-back). */
static void bounce(const grid_t *g, double *src, double *dst, int y) {
    for (int q = 0; q < Q; q++) {
        const double *in = row(g, src, y - CY[q], q);
        double *out = row(g, dst, y, OPP[q]);
        for (int x = g->s0[y]; x < g->s1[y]; x++) {
            int xs = x - CX[q];
            if (xs >= 0 && xs < g->nx) out[x] = in[xs];
        }
    }
}

void step_row(const grid_t *g, double *src, double *dst, int y,
              double omega, kernel_fn k) {
    int nx = g->nx, s0 = g->s0[y], s1 = g->s1[y];
    if (s0 == s1) {                     /* red bez cvrstih celija */
        k(g, src, dst, y, 1, nx - 1, omega);
    } else if (s1 - s0 == nx) {         /* zid kanala */
        bounce(g, src, dst, y);
        return;
    } else {                            /* red koji sece krug */
        k(g, src, dst, y, 1, s0, omega);
        bounce(g, src, dst, y);
        k(g, src, dst, y, s1, nx - 1, omega);
    }
    open_boundary(g, src, dst, y, omega, 0);
    open_boundary(g, src, dst, y, omega, 1);
}

void row_macro(const grid_t *g, double *f, int y, double *m) {
    for (int x = 0; x < g->nx; x++) {
        double r = 0, u = 0, v = 0;
        if (x < g->s0[y] || x >= g->s1[y])
            for (int q = 0; q < Q; q++) {
                double a = row(g, f, y, q)[x];
                r += a; u += CX[q] * a; v += CY[q] * a;
            }
        m[3 * x] = r;
        m[3 * x + 1] = r > 0 ? u / r : 0;
        m[3 * x + 2] = r > 0 ? v / r : 0;
    }
}

double fluid_mass(const grid_t *g, double *f) {
    double s = 0;
    for (int y = 1; y <= g->rows; y++)
        for (int q = 0; q < Q; q++) {
            const double *r = row(g, f, y, q);
            for (int x = 0; x < g->nx; x++)
                if (x < g->s0[y] || x >= g->s1[y]) s += r[x];
        }
    return s;
}

void cylinder_force(const grid_t *g, double *f, const params_t *p,
                    double *fx, double *fy) {
    *fx = *fy = 0;
    int r = (int)(p->d / 2) + 2, c = (int)p->yc + 1 - g->y0;
    for (int y = c - r; y <= c + r; y++) {
        if (y < 1 || y > g->rows || g->s1[y] - g->s0[y] == g->nx) continue;
        for (int x = g->s0[y]; x < g->s1[y]; x++)
            for (int q = 1; q < Q; q++) {
                int xs = x - CX[q], ys = y - CY[q];
                if (xs >= g->s0[ys] && xs < g->s1[ys]) continue;
                double a = 2 * row(g, f, ys, q)[xs];
                *fx += CX[q] * a;
                *fy += CY[q] * a;
            }
    }
}

void write_fields(const grid_t *g, double *f, const char *path) {
    FILE *o = fopen(path, "wb");
    double *m = malloc(3 * g->nx * sizeof(double));
    if (!o || !m) { perror(path); exit(1); }
    for (int y = 1; y <= g->rows; y++) {
        row_macro(g, f, y, m);
        fwrite(m, sizeof(double), 3 * g->nx, o);
    }
    free(m);
    fclose(o);
}

void report(const char *v, const params_t *p, int procs, int threads,
            double t, double mass) {
    /* verzija,kernel,nx,ny,koraci,procesi,niti,vreme[s],MLUPS,masa */
    printf("%s,%s,%d,%d,%d,%d,%d,%.6f,%.3f,%.12e\n", v, p->kernel, p->nx, p->ny,
           p->steps, procs, threads, t,
           (double)p->nx * p->ny * p->steps / t / 1e6, mass);
}
