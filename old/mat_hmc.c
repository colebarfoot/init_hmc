/**
 * Author: Cole Barfoot
 * Date: 03-10-2026
 *
 * Description:
 **/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "matrix.h"

#define NTHERM 1000
#define NITER (int)1e6

typedef struct {
    int l;
    double eps;
    double tau;
} MolDyn;

typedef struct {
    int naccept;
    double *S_N2;
    double *tr_phi2;
    double *tr_phi4;
    double *delh;
} Obs;

typedef struct {
    double avg;
    double std;
} Est;

static MolDyn md;
static int nmat;

int set_nmat(int nval);
int set_md(int l, double eps);
int change_l(int l);
int change_eps(double eps);
Obs obs_alloc(int n);
void obs_free(Obs *o);
int box_muller(double *p, double *q);
double calc_action(int n, cmplx (*phi)[n], cmplx (*phi2)[n]);
double calc_hamiltonian(int n, cmplx (*phi)[n], 
        cmplx (*phi2)[n], cmplx(*pi)[n],
        double *act);
void calc_force(int n, cmplx (*force)[n], 
        cmplx (*phi)[n], cmplx (*phi2)[n], 
        cmplx (*phi3)[n]);
void trajectory(int n, cmplx (*phi)[n], 
        cmplx (*phi2)[n], cmplx (*phi3)[n], 
        cmplx (*pi)[n], cmplx (*force)[n]);
int reversibility(int n, cmplx (*phi0)[n]);
int molecular_dynamics(int n, cmplx (*phi)[n], 
        double *h_i, double *h_f,
        double *s_i, double *s_f);
Est estimate(int n, double *obs);
void print_estimate(char *s, Est e);

int main(void)
{
    // initialise rng
    long seed = time(NULL);
    srand48(seed);
    
    // set md params
    set_nmat(10);
    set_md(10, 0.1);
    change_l(8);

    cmplx (*phi)[nmat] = malloc(nmat * (sizeof *phi));
    cmplx (*phiprev)[nmat] = malloc(nmat * (sizeof *phiprev));
    Obs o = obs_alloc(NITER);
    
    for (int i = 0; i < nmat; i++)
        for (int j = 0; j < nmat; j++)
            phi[i][j] = 0.0;
    
    reversibility(nmat, phi);

    for (int i = 0; i < NTHERM+NITER; i++) {
        double h_i, h_f, s_i, s_f;

        memcpy(phiprev, phi, nmat * (sizeof *phi));

        molecular_dynamics(nmat, phi, &h_i, &h_f, &s_i, &s_f);
        
        double dh = h_f - h_i;
        double r = 1.0 - drand48();
        double act;
        if(exp(-dh) > r) {
            o.naccept++;
            act = s_f;
        } else {
            memcpy(phi, phiprev, nmat * (sizeof *phiprev));
            act = s_i;
        }

        if (i >= NTHERM) {
            o.S_N2[i-NTHERM] = act/(double)(nmat*nmat);
            o.delh[i-NTHERM] = dh;
        }
    }
    
    Est S_N2_est = estimate(NITER, o.S_N2);
    Est delh_est = estimate(NITER, o.delh);

    double *edelh = malloc(NITER * (sizeof *edelh));
    for (int i = 0; i < NITER; i++)
        edelh[i] = exp(-1.0*o.delh[i]);
    Est edelh_est = estimate(NITER, edelh);
    free(edelh);

    print_estimate("S/N2", S_N2_est);
    print_estimate("delh", delh_est);
    print_estimate("e(-delh)", edelh_est);

    printf("acceptance rate: %.4f\n", (float)o.naccept/NITER);
    
    free(phi);
    free(phiprev);
    obs_free(&o);

    return 0;
}

int set_nmat(int nval)
{
    nmat = nval;

    return 0;
}

int set_md(int l, double eps)
{
    md.l = l;
    md.eps = eps;
    
    md.tau = md.l * md.eps;

    return 0;
}

int change_l(int l)
{
    md.l = l;
    md.eps = md.tau/md.l;

    return 0;
}

Obs obs_alloc(int n)
{
    Obs o;
    
    o.naccept = 0;
    o.S_N2 = malloc(n * (sizeof *o.S_N2));
    o.delh = malloc(n * (sizeof *o.delh));

    return o;
}

void obs_free(Obs *o)
{
    free(o->S_N2);
    free(o->delh);
}

int box_muller(double *p, double *q)
{
    double r, s;

    r = 1.0 - drand48();
    s = 1.0 - drand48();

    *p = sqrt(-2e0*log(r)) * sin(2e0*M_PI*s);
    *q = sqrt(-2e0*log(r)) * cos(2e0*M_PI*s);

    return 0;
}

double calc_action(int n, cmplx (*phi)[n], cmplx(*phi2)[n])
{
    mat_mul(n, phi2, phi, phi);

    double action = 0.0;
    for (int i = 0; i < n; i++)
        action += 0.5*creal(phi2[i][i]);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            action += 0.25*creal(phi2[i][j]*phi2[j][i]);
    action *= n;

    return action;
}

double calc_hamiltonian(int n, cmplx (*phi)[n], 
        cmplx (*phi2)[n], cmplx (*pi)[n],
        double *act)
{
    *act = calc_action(n, phi, phi2);
    
    double ham = *act;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            ham += 0.5 * creal(pi[i][j]*pi[j][i]);

    return ham;
}

void calc_force(int n, cmplx (*force)[n], 
        cmplx (*phi)[n], cmplx (*phi2)[n],
        cmplx (*phi3)[n])
{
    mat_mul(n, phi2, phi, phi);
    mat_mul(n, phi3, phi2, phi);

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            force[i][j] = (cmplx)n*(phi[i][j] + phi3[i][j]);
}

void trajectory(int n, cmplx (*phi)[n], 
        cmplx (*phi2)[n], cmplx (*phi3)[n],
        cmplx (*pi)[n], cmplx (*force)[n])
{
    // inital step
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            phi[i][j] += (cmplx)(0.5*md.eps)*pi[i][j];
    
    // stepping through 
    for (int i = 1; i < md.l; i++) {
        calc_force(n, force, phi, phi2, phi3);
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < n; k++) {
                pi[j][k] += (cmplx)(-1.0*md.eps)*force[j][k];
                phi[j][k] += (cmplx)md.eps*pi[j][k];
            }
        }
    }
    
    // final step
    calc_force(n, force, phi, phi2, phi3);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            pi[i][j] += (cmplx)(-1.0*md.eps)*force[i][j];
            phi[i][j] += (cmplx)(0.5*md.eps)*pi[i][j];
        }
    }
}

void random_pi(int n, cmplx (*pi)[n])
{
    // random gaussian hermitian momentum matrix
    double r1, r2;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            box_muller(&r1, &r2);
            pi[i][j] = r1/sqrt(2.0) + I*r2/sqrt(2.0);
            pi[j][i] = r1/sqrt(2.0) - I*r2/sqrt(2.0);
        }
    }
    for (int i = 0; i < n; i++) {
        box_muller(&r1, &r2);
        pi[i][i] = r1;
    }
}

int reversibility(int n, cmplx (*phi0)[n])
{
    cmplx (*phi)[n] = malloc(n * (sizeof *phi));
    cmplx (*phi2)[n] = malloc(n * (sizeof *phi2));
    cmplx (*phi3)[n] = malloc(n * (sizeof *phi3));
    cmplx (*pi)[n] = malloc(n * (sizeof *pi));
    cmplx (*pi0)[n] = malloc(n * (sizeof *pi0));
    cmplx (*force)[n] = malloc(n * (sizeof *force));
   
    memcpy(phi, phi0, n * (sizeof *phi0));

    random_pi(n, pi0);
    memcpy(pi, pi0, n * (sizeof *pi));

    trajectory(n, phi, phi2, phi3, pi, force);

    mat_scale_inplace(n, -1.0, pi);

    trajectory(n, phi, phi2, phi3, pi, force);

    mat_scale_inplace(n, -1.0, pi);
    
    double sum_dphi, sum_dpi;
    sum_dphi = sum_dpi = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            sum_dphi += cabs(phi[i][j] - phi0[i][j]);
            sum_dpi += cabs(pi[i][j] - pi0[i][j]);
        }
    }
    sum_dphi /= (double)n*n;
    sum_dpi /= (double)n*n;

    printf("reversibility: "
           "<(phi-phi0)> = %.3e; " 
           "<(pi-pi0)> = %.3e\n", 
           sum_dphi, sum_dpi);
    
    free(phi);
    free(phi2);
    free(phi3);
    free(pi);
    free(pi0);
    free(force);

    return 0;
}

int molecular_dynamics(int n, cmplx (*phi)[n], 
        double *h_i, double *h_f,
        double *s_i, double *s_f)
{
    cmplx (*phi2)[n] = malloc(n * (sizeof *phi2));
    cmplx (*phi3)[n] = malloc(n * (sizeof *phi3));
    cmplx (*pi)[n] = malloc(n * (sizeof *pi));
    cmplx (*force)[n] = malloc(n * (sizeof *force));
    
    random_pi(n, pi);
    
    // calculate initial hamiltonian
    *h_i = calc_hamiltonian(n, phi, phi2, pi, s_i);

    // time evolution
    trajectory(n, phi, phi2, phi3, pi, force);

    // calculate final hamiltonian
    *h_f = calc_hamiltonian(n, phi, phi2, pi, s_f);

    free(phi2);
    free(phi3);
    free(pi);
    free(force);

    return 0;
}

Est estimate(int n, double *obs)
{
    Est e = { 0.0, 0.0 };
    double avg2 = 0.0;

    for (int i = 0; i < n; i++) {
        e.avg += obs[i]/n;
        avg2 += obs[i]*obs[i]/n;
    }
    
    e.std = sqrt((avg2 - e.avg*e.avg)/n);

    return e;
}

void print_estimate(char *s, Est e)
{
    printf("<%s>: %.6f ± (naive) %.6f\n", s, e.avg, e.std);
}
