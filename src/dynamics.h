#ifndef DYNAMICS_H
#define DYNAMICS_H

#include "types.h"

// ----- allocate memory -----
Obs obs_alloc(void);
Hist hist_alloc(int nbins, double max, double min);

void hist_free(Hist *h);
void obs_free(Obs *o);

// ----- configure sim -----
void set_omega2(double nval);
void set_md(int l, double eps);

// ----- run hmc -----
void run_hmc(double *x, Obs *o, Integrator fa);
int reversibility(double *x0, Integrator fa);

#endif
