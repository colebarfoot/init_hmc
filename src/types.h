#ifndef TYPES_H
#define TYPES_H

#include <complex.h>

typedef double complex cmplx;

typedef enum { FFT_FORWARD, FFT_INV } FFTDir;

// molecular dynamics parameters
typedef struct {
    double eps;
    int l;
    double tau;
} MolDyn;

// histogram data
typedef struct {
    long nhist;
    double max;
    double min;
    double w;
    double *hist;
} Hist;

// simulation observables
typedef struct {
    int naccept;
    double *dh;
    double *avg_x;
    double *avg_xx;
    double *g;
    double *g2;
    double *g_err;
    Hist x_hist;
} Obs;

// observable statistics
typedef struct {
    double avg;
    double std;
    double tau;
    int m;
    double dtau;
    double err;
} Estimate;

typedef enum { PLAIN_HMC, FA_HMC } Integrator;

#endif
