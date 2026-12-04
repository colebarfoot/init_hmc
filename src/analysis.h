#ifndef ANALYSIS_H
#define ANALYSIS_H

#include "types.h"
#include "dynamics.h"
#include "obs.h"

// ----- typedef -----

// observable statistics
typedef struct {
    double avg;
    double std;
    double tau;
    int m;
    double dtau;
    double err;
} Estimate;

// ----- analysis -----
double latt_avg(int n, cmplx *obs);
void hist_count(int n, int nbins, double min, Hist *h, cmplx *obs);
void hist_norm(int nbins, Hist *h);
double tau_int(int n, cmplx *obs, int *mp);
double covariance(int n, cmplx *obs, int a, double obs_avg);
Estimate analyse(int n, cmplx *obs);

// ----- output -----
void print_obs(int ntraj, Obs *o);
void write_data(const char *fout, int n, int ncols, cmplx *cols[]);

#endif
