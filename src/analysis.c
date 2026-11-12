#include "consts.h"
#include "types.h"
#include "analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// ----- analysis -----

// returns average value of observable over lattice
double latt_avg(double *obs)
{
    double obs_avg = 0.0;
    for (int i = 0; i < N; i++)
        obs_avg += obs[i]/N;

    return obs_avg;
}

// bins values of an observable for some configuration
void hist_count(Hist *h, double *obs)
{
    for (int i = 0; i < N; i++) {
        int b = (int)floor((obs[i]-XMIN)/h->w);
        if (b >= 0 && b < NBINS)
            h->hist[b] += 1.0;
        h->nhist++;
    }
}

// normalises histogram
void hist_norm(Hist *h)
{
    double x_norm = h->w * (double)h->nhist;
    for (int i = 0; i < NBINS; i++)
        h->hist[i] /= x_norm;
}

// integrated autocorrelation time from Joseph
double tau_int(double *obs, int n, int *mp)
{
    double obs_avg = 0.0;
    for (int i = 0; i < n; i++)
        obs_avg += obs[i];
    obs_avg /= n;

    int m;
    double gamma0 = covariance(obs, n, 0, obs_avg);
    double tau = 0.5;
    for (m = 1; m < n; m++) {
        tau += covariance(obs, n, m, obs_avg)/gamma0;
        if (m >= 4.0*tau + 1.0)
            break;
    }

    *mp = m;

    return tau;
}

double covariance(double *obs, int n, int a, double obs_avg)
{
    double sum = 0.0;
    for (int i = 0; i < (n-a); i++)
        sum += (obs[i] - obs_avg)*(obs[i+a] - obs_avg);
    return sum/(n-a);
}

Estimate analyse(int n, double *obs)
{
    Estimate est;
    
    est.avg = est.std = 0.0;
    double avg2 = 0.0;
    for (int i = 0; i < n; i++) {
        est.avg += obs[i]/n;
        avg2 += obs[i]*obs[i]/n;
    }
    est.std = sqrt((avg2 - est.avg*est.avg)/n);

    est.tau = tau_int(obs, n, &est.m);
    est.dtau = sqrt((4.0*est.m + 2.0)/n) * est.tau;
    est.err = est.std * sqrt(2.0*est.tau);

    return est;
}

void print_obs(Obs *o)
{
    Estimate dh_mean = analyse(NTRAJ, o->dh);
    Estimate x_mean = analyse(NTRAJ, o->avg_x);
    Estimate xx_mean = analyse(NTRAJ, o->avg_xx);
    
    double *edh = malloc(NTRAJ * (sizeof *edh));
    for (int i = 0; i < NTRAJ; i++)
        edh[i] = exp(-o->dh[i]);
    Estimate edh_mean = analyse(NTRAJ, edh);
    free(edh);

    printf("<dh>: %.6f ± %.6f\n", dh_mean.avg, dh_mean.err);
    printf("<e^dh>: %.6f ± %.6f\n", edh_mean.avg, edh_mean.err);
    printf("<x>: %.6f ± %.6f\n", x_mean.avg, x_mean.err);
    printf("<x^2>: %.6f ± %.6f\n", xx_mean.avg, xx_mean.err);

    printf("acceptance rate: %f\n", (float)o->naccept/NTRAJ);
}

void write_data(const char *fout, int n, int ncols, double *cols[])
{
    FILE *out = fopen(fout, "w");
    if (out == NULL) {
        perror(fout);
        exit(EXIT_FAILURE);
    }
    
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < ncols; j++)
            fprintf(out, "%.6e ", cols[j][i]);
        fprintf(out, "\n");
    }

    fclose(out);
}
