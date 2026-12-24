/* Rucno vektorizovana jezgra: AVX2 + FMA, 4 celije po instrukciji. */
#include "lbm.h"
#include <immintrin.h>

typedef __m256d V;
#define ADD _mm256_add_pd
#define SUB _mm256_sub_pd
#define MUL _mm256_mul_pd
#define SET _mm256_set1_pd
#define FMA _mm256_fmadd_pd     /* a*b + c */
#define FNMA _mm256_fnmadd_pd   /* c - a*b */

typedef struct { const double *i[Q]; double *o[Q]; double omega; } ctx_t;

/* Jedna grupa od 4 celije; STORE je obican ili "streaming" upis. */
#define CELL4(X, STORE) do {                                                   \
    V f0 = _mm256_loadu_pd(c.i[0] + (X)), f1 = _mm256_loadu_pd(c.i[1] + (X));  \
    V f2 = _mm256_loadu_pd(c.i[2] + (X)), f3 = _mm256_loadu_pd(c.i[3] + (X));  \
    V f4 = _mm256_loadu_pd(c.i[4] + (X)), f5 = _mm256_loadu_pd(c.i[5] + (X));  \
    V f6 = _mm256_loadu_pd(c.i[6] + (X)), f7 = _mm256_loadu_pd(c.i[7] + (X));  \
    V f8 = _mm256_loadu_pd(c.i[8] + (X));                                      \
    /* sabiranje u obliku stabla skracuje lanac zavisnosti (ILP) */            \
    V s48 = ADD(f4, f8), s57 = ADD(f5, f7), s45 = ADD(f4, f5);                 \
    V s78 = ADD(f7, f8);                                                       \
    V rho = ADD(ADD(ADD(f0, ADD(f1, f2)), ADD(f3, f6)), ADD(s48, s57));        \
    V inv = _mm256_div_pd(one, rho);                                           \
    V ux = MUL(ADD(SUB(f1, f2), SUB(s48, s57)), inv);                          \
    V uy = MUL(ADD(SUB(f3, f6), SUB(s45, s78)), inv);                          \
    V base = FNMA(c15, FMA(ux, ux, MUL(uy, uy)), one);                         \
    V r1 = MUL(ow1, rho), r2 = MUL(ow2, rho);                                  \
    V a = ADD(ux, uy), b = SUB(uy, ux);                                        \
    V ex = MUL(r1, FMA(c45, MUL(ux, ux), base)), dx = MUL(r1, MUL(c3, ux));    \
    V ey = MUL(r1, FMA(c45, MUL(uy, uy), base)), dy = MUL(r1, MUL(c3, uy));    \
    V ea = MUL(r2, FMA(c45, MUL(a, a), base)),   da = MUL(r2, MUL(c3, a));     \
    V eb = MUL(r2, FMA(c45, MUL(b, b), base)),   db = MUL(r2, MUL(c3, b));     \
    STORE(c.o[0] + (X), FMA(keep, f0, MUL(MUL(ow0, rho), base)));              \
    STORE(c.o[1] + (X), FMA(keep, f1, ADD(ex, dx)));                           \
    STORE(c.o[2] + (X), FMA(keep, f2, SUB(ex, dx)));                           \
    STORE(c.o[3] + (X), FMA(keep, f3, ADD(ey, dy)));                           \
    STORE(c.o[6] + (X), FMA(keep, f6, SUB(ey, dy)));                           \
    STORE(c.o[4] + (X), FMA(keep, f4, ADD(ea, da)));                           \
    STORE(c.o[7] + (X), FMA(keep, f7, SUB(ea, da)));                           \
    STORE(c.o[5] + (X), FMA(keep, f5, ADD(eb, db)));                           \
    STORE(c.o[8] + (X), FMA(keep, f8, SUB(eb, db)));                           \
} while (0)

#define CONSTANTS                                                              \
    const V one = SET(1.0), c15 = SET(1.5), c45 = SET(4.5), c3 = SET(3.0);     \
    const V ow0 = SET(omega * W0), ow1 = SET(omega * W1), ow2 = SET(omega * W2);\
    const V keep = SET(1.0 - omega)

static inline ctx_t make_ctx(const grid_t *g, double *src, double *dst, int y) {
    ctx_t c;
    for (int q = 0; q < Q; q++) {
        c.i[q] = row(g, src, y - CY[q], q) - CX[q];
        c.o[q] = row(g, dst, y, q);
    }
    return c;
}

/* Skalarno se obradjuju celije do prve adrese poravnate na 32 B i ostatak. */
static inline int aligned_start(int xa, int xb) {
    int x = (xa + 3) & ~3;
    return x < xb ? x : xb;
}

void kernel_avx2(const grid_t *g, double *src, double *dst,
                 int y, int xa, int xb, double omega) {
    const ctx_t c = make_ctx(g, src, dst, y);
    CONSTANTS;
    int x = aligned_start(xa, xb);
    kernel_scalar(g, src, dst, y, xa, x, omega);
    for (; x + 4 <= xb; x += 4) CELL4(x, _mm256_store_pd);
    kernel_scalar(g, src, dst, y, x, xb, omega);
}

/* Petlja odmotana dva puta: dve nezavisne grupe po iteraciji. */
void kernel_avx2u(const grid_t *g, double *src, double *dst,
                  int y, int xa, int xb, double omega) {
    const ctx_t c = make_ctx(g, src, dst, y);
    CONSTANTS;
    int x = aligned_start(xa, xb);
    kernel_scalar(g, src, dst, y, xa, x, omega);
    for (; x + 8 <= xb; x += 8) {
        CELL4(x, _mm256_store_pd);
        CELL4(x + 4, _mm256_store_pd);
    }
    for (; x + 4 <= xb; x += 4) CELL4(x, _mm256_store_pd);
    kernel_scalar(g, src, dst, y, x, xb, omega);
}

/* Upis mimo kesa: odrediste se ne ucitava pre upisa. */
void kernel_avx2nt(const grid_t *g, double *src, double *dst,
                   int y, int xa, int xb, double omega) {
    const ctx_t c = make_ctx(g, src, dst, y);
    CONSTANTS;
    int x = aligned_start(xa, xb);
    kernel_scalar(g, src, dst, y, xa, x, omega);
    for (; x + 4 <= xb; x += 4) CELL4(x, _mm256_stream_pd);
    _mm_sfence();
    kernel_scalar(g, src, dst, y, x, xb, omega);
}
