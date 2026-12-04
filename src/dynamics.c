#include "dynamics.h"
#include "types.h"
#include "matrix.h"
#include "fft.h"
#include "matrix.h"
#include "rng.h"
#include "analysis.h"
#include "models.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

// ----- typedefs -----
static MolDyn md;

static void molecular_dynamics(Mat x, double *h_i, double *h_f, ModelType model);

// ----- allocate memory -----
static Hist hist_alloc(int nbins, double max, double min);
static void hist_free(Hist *h);

void run_hmc(Params pm, Mat x, Obs *o, ModelType model)
{
    int rows = x.rows;
    int cols = x.cols;

    Mat xprev = mat_alloc(rows, cols);

    for (int step = 0; step < pm.ntherm+pm.ntraj; step++){
        mat_cpy(xprev, x);

        double h_i, h_f;
        molecular_dynamics(x, &h_i, &h_f, model);

        double dh = h_f - h_i;
        double r = rand_metropolis();
        if (exp(-dh) > r) {
            if (step >= pm.ntherm) 
                o->naccept++;
        } else {
            mat_cpy(x, xprev);
        }

        if (step >= pm.ntherm) {
            o->dh[step-pm.ntherm] = dh;
            o->avg_x[step-pm.ntherm] = latt_avg(pm.n, x.data);
            cmplx xx[pm.n];
            for (int j = 0; j < pm.n; j++)
                xx[j] = x.data[j]*x.data[j];
            o->avg_xx[step-pm.ntherm] = latt_avg(pm.n, xx);
            for (int t = 0; t <= pm.n; t++) {
                double s = 0.0;
                for (int i = 0; i < pm.n; i++)
                    s += x.data[i] * x.data[(i+t)%pm.n];
                double g = s/pm.n;
                o->g[t] += g;
                o->g2[t] += g*g;
            }
            hist_count(pm.n, pm.nbins, pm.xmin, &(o->x_hist), x.data);
        }
    }
    for (int t = 0; t <= pm.n; t++) {
        o->g[t] /= pm.ntraj;
        o->g2[t] /= pm.ntraj;
    }
    hist_norm(pm.nbins, &(o->x_hist));
}

Method choose_model(ModelType model)
{
    Method m;

    switch (model) {
        case PLAIN_QM:
            m.traj = plain_qm_traj;
            m.ham = plain_qm_ham;
            m.sample = plain_qm_sample;
            break;
        case FA_QM:
            m.traj = fa_qm_traj;
            m.ham = fa_qm_ham;
            m.sample = fa_qm_sample;
            break;
        case PLAIN_SPIN:
            m.traj = plain_spin_traj;
            m.ham = plain_spin_ham;
            m.sample = plain_spin_sample;
            break;
        case FA_SPIN:
            m.traj = fa_spin_traj;
            m.ham = fa_spin_ham;
            m.sample = fa_spin_sample;
            break;
        default:
            fprintf(stderr, "Unknown model type: %d\n", model);
            break;
    }
    return m;
}

int reversibility(Mat x, ModelType model)
{
    int rows = x.rows;
    int cols = x.cols;

    double tol = 1e-12;

    Method m = choose_model(model);
    
    Mat x0 = mat_alloc(rows, cols);

    mat_cpy(x0, x);

    Mat p = mat_alloc(rows, cols);
    Mat p0 = mat_alloc(rows, cols);

    m.sample(p);
    mat_cpy(p0, p);

    m.traj(x, p, md);
    
    scalar_mat_mul(-1.0, p);

    m.traj(x, p, md);

    scalar_mat_mul(-1.0, p);

    Mat dx = mat_alloc(rows, cols);
    Mat dp = mat_alloc(rows, cols);
    
    mat_abs_diff(dx, x, x0);
    mat_abs_diff(dp, p, p0);

    double dx_avg = mat_avg(dx);
    double dp_avg = mat_avg(dp);

    printf("reversibility: "
           "<(x-x0)> = %.3e "
           "<(p-p0)> = %.3e\n",
           dx_avg, dp_avg);

    if (dx_avg > tol || dp_avg > tol)
        printf("reversibility test failed\n");
    else
        printf("reversibility test passed\n");

    mat_free(&x0);
    mat_free(&p);
    mat_free(&p0);
    mat_free(&dx);
    mat_free(&dp);

    return 0;
}

static void molecular_dynamics(Mat x, double *h_i, double *h_f, ModelType model)
{
    int rows = x.rows;
    int cols = x.cols;

    Mat p = mat_alloc(rows, cols);
    
    Method m = choose_model(model);

    m.sample(p);

    // calculate initial hamiltonian
    *h_i = m.ham(x, p);

    // run integrator
    m.traj(x, p, md);

    // calculate final hamiltonian
    *h_f = m.ham(x, p);

    mat_free(&p);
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
