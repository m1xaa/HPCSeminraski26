/* Isti kod, ali prevodilac sme da vektorizuje petlju. */
#define KERNEL kernel_auto
#define PRAGMA _Pragma("GCC ivdep")
#include "kernel_scalar.inc"
