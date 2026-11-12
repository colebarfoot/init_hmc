#ifndef ANALYSIS_H
#define ANALYSIS_H

double latt_avg(double *obs);
void hist_count(Hist *h, double *obs);
void hist_norm(Hist *h);
double tau_int(double *obs, int n, int *mp);
double covariance(double *obs, int n, int a, double obs_avg);
Estimate analyse(int n, double *obs);
void print_obs(Obs *o);
void write_data(const char *fout, int n, int ncols, double *cols[]);

#endif
