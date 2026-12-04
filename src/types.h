#ifndef TYPES_H
#define TYPES_H

#include <complex.h>

typedef double complex cmplx;

// molecular dynamics parameters
typedef struct {
    double eps;
    int l;
    double tau;
} MolDyn;

#endif
