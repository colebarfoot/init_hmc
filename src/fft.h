#ifndef FFT_H
#define FFT_H

#include "types.h"
#include "matrix.h"

// ----- typedef -----
typedef enum { FFT_FORWARD, FFT_INV } FFTDir;

// ----- fft -----
void phase_init(int n);
void fft1d(Mat f, FFTDir dir);
void fft2d(Mat f, FFTDir dir);
int test_ft(int n);
void ctor(double *r, cmplx *c, int n);
void rtoc(cmplx *c, double *r, int n);

#endif
