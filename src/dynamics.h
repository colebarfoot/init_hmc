#ifndef DYNAMICS_H
#define DYNAMICS_H

#include "types.h"

// ----- typedef -----

typedef enum { PLAIN_HMC, FA_HMC } Integrator;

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

// ----- functions -----

// ----- run hmc -----
void run_hmc(Params pm, double *x, Obs *o, Integrator fa);
int reversibility(int n, double *x0, Integrator fa);

// ----- configure sim -----
void set_omega2(double nval);
void set_md(int l, double eps);
Params set_params(int n, int ntherm, int ntraj, int nbins, double xmin, double xmax);

// ----- allocate memory -----
Obs obs_alloc(Params pm);
void obs_free(Obs *o);

#endif
