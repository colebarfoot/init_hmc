#ifndef FFT_H
#define FFT_H

#include "types.h"

void phase_init(int n);
void fft_ct(cmplx *a, int n, FFTDir dir);
int test_ft(int n);
void ctor(double *r, cmplx *c, int n);
void rtoc(cmplx *c, double *r, int n);

#endif
