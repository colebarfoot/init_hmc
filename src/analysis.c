#include "types.h"
#include "dynamics.h"
#include "analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// ----- analysis -----

// returns average value of observable over lattice
double latt_avg(int n, cmplx *obs)
{
    double obs_avg = 0.0;
    for (int i = 0; i < n; i++)
        obs_avg += creal(obs[i])/n;

    return obs_avg;
}

// bins values of an observable for some configuration
void hist_count(int n, int nbins, double min, Hist *h, cmplx *obs)
{
    for (int i = 0; i < n; i++) {
        int b = (int)floor((creal(obs[i])-min)/h->w);
        if (b >= 0 && b < nbins)
            h->hist[b] += 1.0;
        h->nhist++;
    }
}

// normalises histogram
void hist_norm(int nbins, Hist *h)
{
    double x_norm = h->w * (double)h->nhist;
    for (int i = 0; i < nbins; i++)
        h->hist[i] /= x_norm;
}

// integrated autocorrelation time from Joseph
double tau_int(int n, cmplx *obs, int *mp)
{
    double obs_avg = latt_avg(n, obs);

    int m;
    double gamma0 = covariance(n, obs, 0, obs_avg);
    double tau = 0.5;
    for (m = 1; m < n; m++) {
        tau += covariance(n, obs, m, obs_avg)/gamma0;
        if (m >= 4.0*tau + 1.0)
            break;
    }

    *mp = m;

    return tau;
}

double covariance(int n, cmplx *obs, int a, double obs_avg)
{
    double sum = 0.0;
    for (int i = 0; i < (n-a); i++)
        sum += (creal(obs[i]) - obs_avg)*(creal(obs[i+a]) - obs_avg);
    return sum/(n-a);
}

Estimate analyse(int n, cmplx *obs)
{
    Estimate est;
 
    est.avg = latt_avg(n, obs);

    double avg2 = 0.0;
    for (int i = 0; i < n; i++) {
        avg2 += creal(obs[i])*creal(obs[i]);
    }
    avg2 /= n;

    est.std = sqrt((avg2 - est.avg*est.avg)/n);

    est.tau = tau_int(n, obs, &est.m);
    est.dtau = sqrt((4.0*est.m + 2.0)/n) * est.tau;
    est.err = est.std * sqrt(2.0*est.tau);

    return est;
}

void print_obs(int ntraj, Obs *o)
{
    Estimate dh_mean = analyse(ntraj, o->dh);
    Estimate x_mean = analyse(ntraj, o->avg_x);
    Estimate xx_mean = analyse(ntraj, o->avg_xx);
    
    cmplx *edh = malloc(ntraj * (sizeof *edh));
    for (int i = 0; i < ntraj; i++)
        edh[i] = exp(-o->dh[i]);
    Estimate edh_mean = analyse(ntraj, edh);
    free(edh);

    printf("<dh>: %.6f ± %.6f\n", dh_mean.avg, dh_mean.err);
    printf("<e^dh>: %.6f ± %.6f\n", edh_mean.avg, edh_mean.err);
    printf("<x>: %.6f ± %.6f\n", x_mean.avg, x_mean.err);
    printf("<x^2>: %.6f ± %.6f\n", xx_mean.avg, xx_mean.err);

    printf("acceptance rate: %f\n", (double)o->naccept/ntraj);
}

void write_data(const char *fout, int n, int ncols, cmplx *cols[])
{
    FILE *out = fopen(fout, "w");
    if (out == NULL) {
        perror(fout);
        exit(EXIT_FAILURE);
    }
    
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < ncols; j++)
            fprintf(out, "%.6e ", creal(cols[j][i]));
        fprintf(out, "\n");
    }

    fclose(out);
}
