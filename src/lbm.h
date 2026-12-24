/* Zajednicki deo svih verzija: D2Q9 Lattice Boltzmann, strujanje oko kruga u kanalu. */
#ifndef LBM_H
#define LBM_H
#include <stddef.h>

#define Q 9
/* Redosled smerova je izabran tako da su smerovi istog cy uzastopni:
 *   0..2: cy = 0,   3..5: cy = +1,   6..8: cy = -1
 * pa se granicni red u MPI verziji salje kao jedna neprekidna poruka. */
static const int CX[Q]  = {0, 1, -1, 0, 1, -1, 0, -1, 1};
static const int CY[Q]  = {0, 0, 0, 1, 1, 1, -1, -1, -1};
static const int OPP[Q] = {0, 2, 1, 6, 7, 8, 3, 4, 5};
#define W0 (4.0 / 9.0)
#define W1 (1.0 / 9.0)
#define W2 (1.0 / 36.0)
static const double W[Q] = {W0, W1, W1, W1, W2, W2, W1, W2, W2};

typedef struct {
    int nx, ny;            /* dimenzije globalne mreze */
    int steps;
    double re, umax;       /* Rejnoldsov broj i najveca brzina na ulazu */
    double d, xc, yc;      /* precnik i centar kruga */
    double omega;          /* 1/tau */
    const char *kernel;    /* scalar | auto | avx2 | avx2u | avx2nt */
    const char *out;       /* binarni izlaz polja (opciono) */
    const char *forces;    /* CSV sa silama na krug (opciono) */
    int every;             /* na koliko koraka se upisuju sile */
} params_t;

/* Jedan (lokalni) deo mreze: redovi 1..rows su stvarni, 0 i rows+1 pomocni. */
typedef struct {
    int nx, rows, y0;      /* y0: globalni indeks lokalnog reda 1 */
    size_t rs;             /* razmak izmedju nizova dva smera, u elementima */
    double *f[2];
    void *raw;
    double *uin;           /* ulazna brzina po redu */
    int *s0, *s1;          /* cvrste celije u redu: [s0, s1) */
} grid_t;

/* Red smera q u redu y: raspored f[y][q][x]. */
static inline double *row(const grid_t *g, double *f, int y, int q) {
    return f + ((size_t)y * Q + q) * g->rs;
}

/* Obrada celija [xa, xb) reda y: prenos (pull) + sudar. */
typedef void (*kernel_fn)(const grid_t *g, double *src, double *dst,
                          int y, int xa, int xb, double omega);
void kernel_scalar(const grid_t *, double *, double *, int, int, int, double);
void kernel_auto  (const grid_t *, double *, double *, int, int, int, double);
void kernel_avx2  (const grid_t *, double *, double *, int, int, int, double);
void kernel_avx2u (const grid_t *, double *, double *, int, int, int, double);
void kernel_avx2nt(const grid_t *, double *, double *, int, int, int, double);
kernel_fn select_kernel(const char *name);

params_t parse_args(int argc, char **argv);
void grid_alloc(grid_t *g, const params_t *p, int y0, int rows);
void grid_init_row(const grid_t *g, int y);
void grid_free(grid_t *g);
void step_row(const grid_t *g, double *src, double *dst, int y,
              double omega, kernel_fn k);
/* rho, ux, uy za red y; cvrste celije dobijaju 0. */
void row_macro(const grid_t *g, double *f, int y, double *m);
/* Sila na krug metodom razmene impulsa. */
void cylinder_force(const grid_t *g, double *f, const params_t *p,
                    double *fx, double *fy);
double fluid_mass(const grid_t *g, double *f);
void write_fields(const grid_t *g, double *f, const char *path);
double now(void);
void report(const char *version, const params_t *p, int procs, int threads,
            double t, double mass);
#endif
