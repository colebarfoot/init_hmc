#ifndef DYNAMICS_H
#define DYNAMICS_H

#include "types.h"
#include "matrix.h"
#include "models.h"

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

// ----- functions -----

// ----- run hmc -----
void run_hmc(Params pm, Mat x, Obs *o, ModelType model);
int reversibility(Mat x0, ModelType model);

// ----- configure sim -----
void set_omega2(double nval);
void set_md(int l, double eps);
Params set_params(int n, int ntherm, int ntraj, int nbins, double xmin, double xmax);

// ----- allocate memory -----
Obs obs_alloc(Params pm);
void obs_free(Obs *o);

#endif
