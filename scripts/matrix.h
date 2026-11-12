#ifndef MATRIX_H
#define MATRIX_H

#include <complex.h>

typedef double complex cmplx;

void print_mat(int n, cmplx (*A)[n], int);
void mat_add(int n, cmplx (*C)[n], cmplx (*A)[n], cmplx (*B)[n]);
void mat_mul(int n, cmplx (*C)[n], cmplx (*A)[n], cmplx (*B)[n]);
void mat_scale(int n, cmplx (*B)[n], cmplx z, cmplx(*A)[n]);
void mat_scale_inplace(int n, cmplx z, cmplx(*A)[n]);
void mat_trans(int n, cmplx(*A_T)[n], cmplx (*A)[n]);
void mat_conj(int n, cmplx (*A_st)[n], cmplx (*A)[n]);
void mat_dagg(int n, cmplx (*A_dagg)[n], cmplx (*A)[n]);
cmplx mat_tr(int n, cmplx(*A)[n]);

#endif
