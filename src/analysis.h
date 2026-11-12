#ifndef ANALYSIS_H
#define ANALYSIS_H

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
double latt_avg(int n, double *obs);
void hist_count(int n, int nbins, double min, Hist *h, double *obs);
void hist_norm(int nbins, Hist *h);
double tau_int(int n, double *obs, int *mp);
double covariance(int n, double *obs, int a, double obs_avg);
Estimate analyse(int n, double *obs);

// ----- output -----
void print_obs(int ntraj, Obs *o);
void write_data(const char *fout, int n, int ncols, double *cols[]);

#endif
