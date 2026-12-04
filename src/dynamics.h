#ifndef DYNAMICS_H
#define DYNAMICS_H

#include "types.h"
#include "matrix.h"
#include "models.h"
#include "obs.h"

// ----- functions -----

// ----- run hmc -----
void run_hmc(Params pm, Mat x, Obs *o, ModelType model, const void *params);
int reversibility(Mat x0, ModelType model, const void *params);

// ----- configure sim -----
void set_md(int l, double eps);
Params set_params(int n, int ntherm, int ntraj, int nbins, double xmin, double xmax);

// ----- allocate memory -----
Obs obs_alloc(Params pm);
void obs_free(Obs *o);

#endif
