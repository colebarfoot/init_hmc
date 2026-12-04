#ifndef OBS_H
#define OBS_H

#include "types.h"

// ----- typedef -----

typedef struct {
    int n;
    int ntherm;
    int ntraj;
    int nbins;
    double xmax;
    double xmin;
} Params;

// histogram data
typedef struct {
    long nhist;
    double max;
    double min;
    double w;
    cmplx *hist;
} Hist;

// simulation observables
typedef struct {
    int naccept;
    cmplx *dh;
    cmplx *avg_x;
    cmplx *avg_xx;
    cmplx *g;
    cmplx *g2;
    cmplx *g_err;
    Hist x_hist;
} Obs;

#endif
