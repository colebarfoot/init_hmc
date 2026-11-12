#include "dynamics.h"
#include "types.h"
#include "consts.h"
#include "fft.h"
#include "rng.h"
#include "analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

// ----- periodic boundary conditions -----
static inline int idxp(int i) { return (i+1) % N; }
static inline int idxm(int i) { return (i-1+N) % N; }

// ----- globals -----
static double omega2;
static MolDyn md;

static int molecular_dynamics(double *x, double *h_i, double *h_f, Integrator fa);

// ----- regular hmc -----
static void random_p(double *p);
static double calc_hamiltonian(double *x, double *p);
static void trajectory(double *x, double *p);

// ----- fourier acceleration -----
static inline double D(int k);
static void random_pi_ft(cmplx *pi_ft);
static double fa_calc_hamiltonian(double *x, double *p);
static void fa_trajectory(double *x, double *p);

// allocate memory for simulaton observables
Obs obs_alloc(void)
{
    Obs o;

    o.naccept = 0;

    o.dh = malloc(NTRAJ * (sizeof *o.dh));

    o.avg_x = malloc(NTRAJ * (sizeof *o.avg_x));
    o.avg_xx = malloc(NTRAJ * (sizeof *o.avg_xx));

    o.g = calloc(N+1, sizeof *o.g);
    o.g2 = calloc(N+1, sizeof *o.g2);
    o.g_err = calloc(N+1, sizeof *o.g_err);

    o.x_hist = hist_alloc(NBINS, XMAX, XMIN);

    return o;
}

// allocate memory for a histogram
Hist hist_alloc(int nbins, double max, double min)
{
    Hist h;

    h.nhist = 0;
    h.max = max;
    h.min = min;
    h.w = (max-min)/nbins;
    h.hist = calloc(nbins, sizeof *h.hist);

    return h;
}

void hist_free(Hist *h)
{
    free(h->hist);
}

void obs_free(Obs *o)
{
    free(o->dh);
    free(o->avg_x);
    free(o->avg_xx);
    free(o->g);
    free(o->g2);
    free(o->g_err);
    hist_free(&(o->x_hist));
}

// ----- configure sim -----

// set free parameter
void set_omega2(double nval)
{
    omega2 = nval;
}

// set molecular dynamics parameters
void set_md(int l, double eps)
{
    md.l = l;
    md.eps = eps;
}

void run_hmc(double *x0, Obs *o, Integrator fa)
{
    double x[N];
    double xprev[N];
    
    memcpy(x, x0, N * (sizeof *x0));

    for (int step = 0; step < NTHERM+NTRAJ; step++){
        memcpy(xprev, x, N * (sizeof *x));

        double h_i, h_f;
        molecular_dynamics(x, &h_i, &h_f, fa);

        double dh = h_f - h_i;
        double r = 1.0 - drand48();
        if (exp(-dh) > r) {
            if (step >= NTHERM) 
                o->naccept++;
        } else {
            memcpy(x, xprev, N * (sizeof *xprev));
        }

        if (step >= NTHERM) {
            o->dh[step-NTHERM] = dh;
            o->avg_x[step-NTHERM] = latt_avg(x);
            double xx[N];
            for (int j = 0; j < N; j++)
                xx[j] = x[j]*x[j];
            o->avg_xx[step-NTHERM] = latt_avg(xx);
            for (int t = 0; t <= N; t++) {
                double s = 0.0;
                for (int i = 0; i < N; i++)
                    s += x[i] * x[(i+t)%N];
                double g = s/N;
                o->g[t] += g;
                o->g2[t] += g*g;
            }
            hist_count(&(o->x_hist), x);
        }
    }
    for (int t = 0; t <= N; t++) {
        o->g[t] /= NTRAJ;
        o->g2[t] /= NTRAJ;
    }
    hist_norm(&(o->x_hist));
}

int reversibility(double *x0, Integrator fa)
{
    double tol = 1e-12;

    double x[N];
    double p[N];
    double p0[N];
    cmplx p0_ft[N];

    memcpy(x, x0, N * (sizeof *x0));
    
    static void (*traj)(double *, double *);
    switch (fa) {
        case FA_HMC:
            random_pi_ft(p0_ft);
            fft_ct(p0_ft, N, FFT_INV);
            ctor(p0, p0_ft, N);
            traj = fa_trajectory;
            break;
        case PLAIN_HMC:
            random_p(p0);
            traj = trajectory;
            break;
        default:
            printf("unknown integrator\n");
            return 1;
    }

    memcpy(p, p0, N * (sizeof *p0));

    traj(x, p);

    for (int i = 0; i < N; i++)
        p[i] *= -1.0;
    
    traj(x, p);

    for (int i = 0; i < N; i++)
        p[i] *= -1.0;

    double dx_avg, dp_avg;
    dx_avg = dp_avg = 0.0;
    for (int i = 0; i < N; i++) {
        dx_avg += fabs(x[i]-x0[i])/N;
        dp_avg += fabs(p[i]-p0[i])/N;
    }

    printf("reversibility: "
           "<(x-x0)> = %.3e "
           "<(p-p0)> = %.3e\n",
           dx_avg, dp_avg);

    if (dx_avg > tol || dp_avg > tol)
        printf("reversibility test failed\n");
    else
        printf("reversibility test passed\n");

    return 0;
}

static int molecular_dynamics(double *x, double *h_i, double *h_f, Integrator fa)
{
    double p[N];
    cmplx p_ft[N];
    
    static void (*traj)(double *, double *);
    static double (*calc_ham)(double *, double *);

    switch (fa) {
        case FA_HMC:
            random_pi_ft(p_ft);
            fft_ct(p_ft, N, FFT_INV);
            ctor(p, p_ft, N);
            traj = fa_trajectory;
            calc_ham = fa_calc_hamiltonian;
            break;
        case PLAIN_HMC:
            random_p(p);
            traj = trajectory;
            calc_ham = calc_hamiltonian;
            break;
        default:
            printf("unknown integrator\n");
            return 1;
    }

    // calculate initial hamiltonian
    *h_i = calc_ham(x, p);

    // run leapfrog
    traj(x, p);

    // calculate final hamiltonian
    *h_f = calc_ham(x, p);

    return 0;
}

static void calc_force(double *force, double *x)
{
    for (int i = 0; i < N; i++) {
        force[i] = -1.0*(x[idxp(i)] - 2.0*x[i] + x[idxm(i)]) 
            + omega2*x[i];
        force[i] *= -1.0 * md.eps;
    }
}

// ----- regular hmc -----

// calculate hamiltonian over lattice with 
//   H = (1/2) sum_{i} (p^2 + (x_{i+1} - x{i})^2 + w^2.x^2)
//
// note: idxp(i) enforces periodic boundary conditions
static double calc_hamiltonian(double *x, double *p)
{
    double h = 0.0;

    for (int i = 0; i < N; i++) {
        double dx = x[idxp(i)] - x[i];
        h += 0.5*(p[i]*p[i] + dx*dx + omega2*x[i]*x[i]);
    }
    
    return h;
}

static void trajectory(double *x, double *p)
{
    double force[N];

    // step 1
    for (int i = 0; i < N; i++)
        x[i] += p[i]*0.5*md.eps;
 
    // stepping through...
    for (int step = 1; step < md.l; step++) {
        calc_force(force, x);
        for (int i = 0; i < N; i++)
            p[i] += force[i];
        for (int i = 0; i < N; i++)
            x[i] += p[i]*md.eps;
    }

    // last step
    calc_force(force, x);
    for (int i = 0; i < N; i++)
        p[i] += force[i];
    for (int i = 0; i < N; i++)
        x[i] += p[i]*0.5*md.eps;
}

static void random_p(double *p)
{
    double r1, r2;
    
    // create random p's
    for (int i = 0; i < N/2; i++) {
        box_muller(&r1, &r2);
        p[i] = r1;
        p[i+(N/2)] = r2;
    }
}

// ----- fourier acceleration -----

static inline double D(int k)
{
    double s = sin((M_PI*k)/N);
    return 4.0*s*s + omega2;
}

static void random_pi_ft(cmplx *pi_ft)
{
    double r1, r2;
    
    double Pi[N];
    memset(Pi, 0, sizeof Pi);
    for (int i = 0; i < N/2; i++) {
        box_muller(&r1, &r2);
        Pi[i] = sqrt(N * D(i)) * r1;
        Pi[i+(N/2)] = sqrt(N * D(i+(N/2))) * r2;
    }

    pi_ft[0] = Pi[0];
    pi_ft[N/2] = Pi[N/2];
    for (int k = 1; k < N/2; k++) {
        pi_ft[k] = (Pi[k] + I * Pi[N-k])/sqrt(2);
        pi_ft[N-k] = conj(pi_ft[k]);
    }
}

static double fa_calc_hamiltonian(double *x, double *p)
{
    double h = 0.0;
    
    cmplx p_ft[N];
    rtoc(p_ft, p, N);
    fft_ct(p_ft, N, FFT_FORWARD);

    for (int i = 0; i < N; i++) {
        double dx = x[idxp(i)] - x[i];
        h += 0.5*(creal(p_ft[i]*conj(p_ft[i]))/(N*D(i))
                  + dx*dx + omega2*x[i]*x[i]);
    }
    
    return h;
}

static void fa_trajectory(double *x, double *p)
{
    int L = md.l;
    double eps = md.eps;
    
    double force[N];

    // initial step
    calc_force(force, x);
    for (int i = 0; i < N; i++)
        p[i] += 0.5*force[i];

    // stepping through..
    cmplx x_ft[N];
    cmplx p_ft[N];
    for (int step = 1; step <= L; step++) {
        rtoc(x_ft, x, N);
        rtoc(p_ft, p, N);
        fft_ct(x_ft, N, FFT_FORWARD);
        fft_ct(p_ft, N, FFT_FORWARD);
        for (int k = 0; k < N; k++)
            x_ft[k] += eps*p_ft[k]/D(k);
        fft_ct(x_ft, N, FFT_INV);
        ctor(x, x_ft, N);
        
        calc_force(force, x);
        double h = (step == L) ? 0.5 : 1.0;
        for (int i = 0; i < N; i++)
            p[i] += h*force[i];
    }
}
