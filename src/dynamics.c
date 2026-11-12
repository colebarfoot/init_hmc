#include "dynamics.h"
#include "types.h"
#include "fft.h"
#include "rng.h"
#include "analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

// ----- typedefs -----

// molecular dynamics parameters
typedef struct {
    double eps;
    int l;
    double tau;
} MolDyn;

typedef struct {
    void (*traj)(int, double *, double *);
    double (*ham)(int, double *, double *);
} Method;

// ----- periodic boundary conditions -----
static inline int idxp(int i, int n) { return (i+1) % n; }
static inline int idxm(int i, int n) { return (i-1+n) % n; }

// ----- globals -----
static double omega2;
static MolDyn md;

// ----- static functions -----

static void molecular_dynamics(int n, double *x, double *h_i, double *h_f, Integrator fa);
static Method integrator(Integrator fa);
static inline double D(int n, int k);
static void random_p(int n, double *p, Integrator fa);

// ----- regular hmc -----
static double calc_hamiltonian(int n, double *x, double *p);
static void trajectory(int n, double *x, double *p);

// ----- fourier acceleration -----
static double fa_calc_hamiltonian(int n, double *x, double *p);
static void fa_trajectory(int n, double *x, double *p);

// ----- allocate memory -----
static Hist hist_alloc(int nbins, double max, double min);
static void hist_free(Hist *h);

void run_hmc(Params pm, double *x0, Obs *o, Integrator fa)
{
    double x[pm.n];
    double xprev[pm.n];
    
    memcpy(x, x0, pm.n * (sizeof *x0));

    for (int step = 0; step < pm.ntherm+pm.ntraj; step++){
        memcpy(xprev, x, pm.n * (sizeof *x));

        double h_i, h_f;
        molecular_dynamics(pm.n, x, &h_i, &h_f, fa);

        double dh = h_f - h_i;
        double r = rand_metropolis();
        if (exp(-dh) > r) {
            if (step >= pm.ntherm) 
                o->naccept++;
        } else {
            memcpy(x, xprev, pm.n * (sizeof *xprev));
        }

        if (step >= pm.ntherm) {
            o->dh[step-pm.ntherm] = dh;
            o->avg_x[step-pm.ntherm] = latt_avg(pm.n, x);
            double xx[pm.n];
            for (int j = 0; j < pm.n; j++)
                xx[j] = x[j]*x[j];
            o->avg_xx[step-pm.ntherm] = latt_avg(pm.n, xx);
            for (int t = 0; t <= pm.n; t++) {
                double s = 0.0;
                for (int i = 0; i < pm.n; i++)
                    s += x[i] * x[(i+t)%pm.n];
                double g = s/pm.n;
                o->g[t] += g;
                o->g2[t] += g*g;
            }
            hist_count(pm.n, pm.nbins, pm.xmin, &(o->x_hist), x);
        }
    }
    for (int t = 0; t <= pm.n; t++) {
        o->g[t] /= pm.ntraj;
        o->g2[t] /= pm.ntraj;
    }
    hist_norm(pm.nbins, &(o->x_hist));
}

int reversibility(int n, double *x0, Integrator fa)
{
    double tol = 1e-12;

    double x[n], p[n];

    memcpy(x, x0, n * (sizeof *x0));
    
    Method m = integrator(fa);

    random_p(n, p, fa);

    double p0[n];
    memcpy(p0, p, n * (sizeof *p));

    m.traj(n, x, p);

    for (int i = 0; i < n; i++)
        p[i] *= -1.0;
    
    m.traj(n, x, p);

    for (int i = 0; i < n; i++)
        p[i] *= -1.0;

    double dx_avg, dp_avg;
    dx_avg = dp_avg = 0.0;
    for (int i = 0; i < n; i++) {
        dx_avg += fabs(x[i]-x0[i])/n;
        dp_avg += fabs(p[i]-p0[i])/n;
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

static void molecular_dynamics(int n, double *x, double *h_i, double *h_f, Integrator fa)
{
    double p[n];
    
    Method m = integrator(fa);

    random_p(n, p, fa);

    // calculate initial hamiltonian
    *h_i = m.ham(n, x, p);

    // run leapfrog
    m.traj(n, x, p);

    // calculate final hamiltonian
    *h_f = m.ham(n, x, p);
}

static Method integrator(Integrator fa)
{
    switch (fa) {
        case FA_HMC:
            return (Method){ fa_trajectory, fa_calc_hamiltonian };
        case PLAIN_HMC:
            return (Method){ trajectory, calc_hamiltonian };
        default:
            fprintf(stderr, "unknown integrator: %d\n", fa);
            exit(1);
    }
}

static void calc_force(int n, double *force, double *x)
{
    for (int i = 0; i < n; i++) {
        force[i] = -1.0*(x[idxp(i, n)] - 2.0*x[i] + x[idxm(i, n)]) 
            + omega2*x[i];
    }
}

static void random_p(int n, double *p, Integrator fa)
{
    double r1, r2;

    // create random p's
    if (fa == PLAIN_HMC) {
        for (int i = 0; i < n/2; i++) {
            box_muller(&r1, &r2);
            p[i] = r1;
            p[i+(n/2)] = r2;
        }
    } else if (fa == FA_HMC) {
        double pi[n];
        cmplx p_ft[n];
        memset(pi, 0, sizeof pi);
        memset(p_ft, 0, sizeof p_ft);

        for (int i = 0; i < n/2; i++) {
            box_muller(&r1, &r2);
            pi[i] = sqrt(n * D(n, i)) * r1;
            pi[i+(n/2)] = sqrt(n * D(n, i+(n/2))) * r2;
        }

        p_ft[0] = pi[0];
        p_ft[n/2] = pi[n/2];

        for (int k = 1; k < n/2; k++) {
            p_ft[k] = (pi[k] + I * pi[n-k])/sqrt(2);
            p_ft[n-k] = conj(p_ft[k]);
        }
        
        fft_ct(p_ft, n, FFT_INV);
        ctor(p, p_ft, n);
    } else {            
        fprintf(stderr, "unknown integrator: %d\n", fa);
    }
}

// ----- regular hmc -----

// calculate hamiltonian over lattice with 
//   H = (1/2) sum_{i} (p^2 + (x_{i+1} - x{i})^2 + w^2.x^2)
//
// note: idxp(i) enforces periodic boundary conditions
static double calc_hamiltonian(int n, double *x, double *p)
{
    double h = 0.0;

    for (int i = 0; i < n; i++) {
        double dx = x[idxp(i, n)] - x[i];
        h += 0.5*(p[i]*p[i] + dx*dx + omega2*x[i]*x[i]);
    }
    
    return h;
}

static void trajectory(int n, double *x, double *p)
{
    int L = md.l;
    double eps = md.eps;

    double force[n];

    // step 1
    for (int i = 0; i < n; i++)
        x[i] += p[i]*0.5*eps;
 
    // stepping through...
    for (int step = 1; step < L; step++) {
        calc_force(n, force, x);
        for (int i = 0; i < n; i++)
            p[i] += -1.0*eps*force[i];
        for (int i = 0; i < n; i++)
            x[i] += p[i]*eps;
    }

    // last step
    calc_force(n, force, x);
    for (int i = 0; i < n; i++)
        p[i] += -1.0*eps*force[i];
    for (int i = 0; i < n; i++)
        x[i] += p[i]*0.5*eps;
}

// ----- fourier acceleration -----

static inline double D(int n, int k)
{
    double s = sin((M_PI*k)/n);
    return 4.0*s*s + omega2;
}

static double fa_calc_hamiltonian(int n, double *x, double *p)
{
    double h = 0.0;
    
    cmplx p_ft[n];
    rtoc(p_ft, p, n);
    fft_ct(p_ft, n, FFT_FORWARD);

    for (int i = 0; i < n; i++) {
        double dx = x[idxp(i, n)] - x[i];
        h += 0.5*(creal(p_ft[i]*conj(p_ft[i]))/(n*D(n, i))
                  + dx*dx + omega2*x[i]*x[i]);
    }
    
    return h;
}

static void fa_trajectory(int n, double *x, double *p)
{
    int L = md.l;
    double eps = md.eps;
    
    double force[n];

    // initial step
    calc_force(n, force, x);
    for (int i = 0; i < n; i++)
        p[i] += -0.5*eps*force[i];

    // stepping through..
    cmplx x_ft[n];
    cmplx p_ft[n];
    for (int step = 1; step <= L; step++) {
        rtoc(x_ft, x, n);
        rtoc(p_ft, p, n);
        fft_ct(x_ft, n, FFT_FORWARD);
        fft_ct(p_ft, n, FFT_FORWARD);
        for (int k = 0; k < n; k++)
            x_ft[k] += eps*p_ft[k]/D(n, k);
        fft_ct(x_ft, n, FFT_INV);
        ctor(x, x_ft, n);
        
        calc_force(n, force, x);
        double h = (step == L) ? 0.5 : 1.0;
        for (int i = 0; i < n; i++)
            p[i] += -h*eps*force[i];
    }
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

Params set_params(int n, int ntherm, int ntraj, int nbins, double xmin, double xmax)
{
    Params pm;

    pm.n = n;
    pm.ntherm = ntherm;
    pm.ntraj = ntraj;
    pm.nbins = nbins;
    pm.xmin = xmin;
    pm.xmax = xmax;

    return pm;
}

// ----- memory -----

// allocate memory for simulaton observables
Obs obs_alloc(Params pm)
{
    Obs o;

    o.naccept = 0;

    o.dh = malloc(pm.ntraj * (sizeof *o.dh));

    o.avg_x = malloc(pm.ntraj * (sizeof *o.avg_x));
    o.avg_xx = malloc(pm.ntraj * (sizeof *o.avg_xx));

    o.g = calloc(pm.n+1, sizeof *o.g);
    o.g2 = calloc(pm.n+1, sizeof *o.g2);
    o.g_err = calloc(pm.n+1, sizeof *o.g_err);

    o.x_hist = hist_alloc(pm.nbins, pm.xmax, pm.xmin);

    return o;
}

// allocate memory for a histogram
static Hist hist_alloc(int nbins, double max, double min)
{
    Hist h;

    h.nhist = 0;
    h.max = max;
    h.min = min;
    h.w = (max-min)/nbins;
    h.hist = calloc(nbins, sizeof *h.hist);

    return h;
}

static void hist_free(Hist *h)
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
