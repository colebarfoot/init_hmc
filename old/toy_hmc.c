/**
 * Author: Cole Barfoot
 * Date: 29-09-2026
 *
 * Description: Hybrid (Hamiltonian) Monte-Carlo 
 * simulation of a single particle classical harmonic
 * oscillator in (0 + 1) dimensions. 
 *
 * References:
 * [1]: Duane, S., Kennedy, A. D., Pendleton, B. J., & Roweth, D. (1987). Hybrid Monte Carlo. 
 * Physics Letters B, 195(2), 216–222. 
 * [2]: Hanada, M. (2018). Markov Chain Monte Carlo for Dummies (arXiv:1808.08490). arXiv. 
 * [3]: Joseph, A. (2020). Markov Chain Monte Carlo Methods in Quantum Field
 * Theories: A Modern Primer. 
 **/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define NTHERM 1000
#define NTRAJ (int)1e7

typedef struct {
    double *x;
    double *xx;
    double *dh;
    int naccept;
} Chain;

typedef struct {
    double eps;
    int L;
} MD;

typedef struct {
    double mean, std, err;
    double tau, dtau;
    int M;
} Stats;

long seed;
static MD md;
static double omega2 = 1.0;

int box_muller(double *, double *);
Chain chain_alloc(void);
void chain_free(Chain *);
void set_md(double, int);
void print_params(void);
double calc_action(double);
double calc_hamiltonian(double, double);
double calc_delh(double);
int trajectory(double *, double *, double *);
void check_trajectory(double);
void trajectory_iterator(double *, double *);
void run_hmc(Chain *, double);
double covariance(double *, int, double);
double tau_int(double *, int *);
Stats analyse(double *, int);
void print_obs(const char *, Stats);
void histogram(double *, int, int, double, double, const char *);
void bin_histogram(double *, int, int, double, double, const char *);

int main(void)
{
    // seed rng
    seed = time(NULL);
    srand48(seed);

    Chain c = chain_alloc();
 
    // set molecular dynamics params (eps, L)
    set_md(1.0, 4);
    
    print_params();
    check_trajectory(0.5);
    
    // do monte-carlo
    run_hmc(&c, 0.0);

    // observables
    Stats x_stats = analyse(c.x, NTRAJ);
    Stats xx_stats = analyse(c.xx, NTRAJ);
    Stats dh_stats = analyse(c.dh, NTRAJ);
    
    // functions of chain data
    double *tmp = malloc(NTRAJ * (sizeof *tmp));
    for (int i = 0; i < NTRAJ; i++)
        tmp[i] = exp(-c.dh[i]);
    Stats e_dh_stats = analyse(tmp, NTRAJ);
    free(tmp);
    
    // print data
    print_obs("<X>", x_stats);
    print_obs("<X^2>", xx_stats);
    print_obs("<delta_h>", dh_stats);
    print_obs("<e^-dh>", e_dh_stats);

    // acceptance rate
    printf("acceptance rate: %.4f\n", (float)c.naccept/NTRAJ);

    // histograms
    histogram(c.x, NTRAJ, 100, -5.0, 5.0, "hmc_x.dat");
    histogram(c.xx, NTRAJ, 100, -5.0, 5.0, "hmc_xx.dat");

    // bin average of x^2
    bin_histogram(c.xx, NTRAJ, 1000, 0.0, 3.0, "hmc_xx_avg.dat");

    chain_free(&c);

    return 0;
}

Chain chain_alloc(void)
{
    Chain c;

    c.naccept = 0;
    c.x = malloc(NTRAJ * (sizeof *c.x));
    c.xx = malloc(NTRAJ * (sizeof *c.xx));
    c.dh = malloc(NTRAJ * (sizeof *c.dh));

    return c;
}

void chain_free(Chain *c)
{
    free(c->x);
    free(c->xx);
    free(c->dh);

    c->x = c->xx = c->dh = NULL;
}

void set_md(double eps, int L)
{
    md.eps = eps;
    md.L = L;
}

void set_omega2(double nval)
{
    omega2 = nval;
}

void print_params(void)
{
    printf("simulation parameters:\n"
            "  trajectories = %.0e,\n"
            "  num timesteps = %d,\n"
            "  seed = %ld,\n"
            "  timestep = %.3f,\n"
            "  omega2 = %.3f\n",
            (double)NTRAJ, md.L, seed, md.eps, omega2);
}

/* gaussian random number generator
 *
 * note: this is very simple but
 * effective
 */
int box_muller(double *p, double *q)
{
    double r, s;

    // uniform random numbers in (0,1]
    r = 1.0 - drand48();
    s = 1.0 - drand48();

    // gaussian random numbers 
    // with weights proportional to e^{-p^2/2} and e^{-q^2/2}
    *p = sqrt(-2.0*log(r)) * sin(2.0*M_PI*s);
    *q = sqrt(-2.0*log(r)) * cos(2.0*M_PI*s);

    return 0;
}

/* calculation of the action */
double calc_action(double x)
{
    // S(x) = (1/2)*w^2*x^2
    double action = 0.5*omega2*x*x;

    return action;
}

/* calculation of the hamiltonian */
double calc_hamiltonian(double x, double p)
{
    // H(x,p) = (1/2)*p^2 + S(x)
    double ham = calc_action(x) + 0.5*p*p;
    
    return ham;
}

// calculation of dH/dx
double calc_delh(double x)
{
    // dH/dx = w^2 * x
    double delh = omega2*x;

    return delh;
}

/* leapfrog algorithm */
void trajectory_iterator(double *xp, double *pp)
{
    double x = *xp;
    double p = *pp;

    // step 1 
    x += p*0.5*md.eps;
 
    // stepping through... 
    double dh;
    for(int i = 1; i < md.L; i++){
        dh = calc_delh(x);
        p -= dh*md.eps;
        x += p*md.eps;
    }

    // last step
    dh = calc_delh(x);
    p -= dh*md.eps;
    x += p*0.5*md.eps;

    *xp = x;
    *pp = p;
}

int trajectory(double *xp, double *h_i, double *h_f)
{
    double x = *xp;
    
    // generate two random numbers sampled from gaussian
    double r1, r2;
    box_muller(&r1, &r2);
    double p = r1;

    // calculate initial hamiltonian
    *h_i = calc_hamiltonian(x, p);
    
    // leapfrog algorithm
    trajectory_iterator(&x, &p);

    // calculate final hamiltonian
    *h_f = calc_hamiltonian(x, p);

    *xp = x;

    return 0;
}

void check_trajectory(double x0)
{
    double x;
    double p, p0;
    double r1, r2;
    
    // run leapfrog integrator
    box_muller(&r1, &r2);
    x = x0;
    p = p0 = r1;
    trajectory_iterator(&x, &p);

    // reverse dynamics
    p *= -1;
    trajectory_iterator(&x, &p);

    // reverse momentum to compare with initial value
    p *= -1;

    printf("reversibility: delta_x = %.3e, delta_p = %.3e\n", 
            fabs(x-x0), fabs(p-p0));
}

void run_hmc(Chain *c, double x0)
{
    double x;
    double h_i, h_f;

    // initial config
    x = x0;
    for(int i = 0; i < NTHERM+NTRAJ; i++){
        double xprev = x;

        trajectory(&x, &h_i, &h_f);

        double dh = h_f-h_i;
        double r = 1.0 - drand48();

        if(exp(-dh) > r) {
            if (i >= NTHERM)
                (c->naccept)++;
        } else {
            x = xprev;
        }

        if (i >= NTHERM) {
            int n = i-NTHERM;
            c->x[n] = x;
            c->xx[n] = x*x;
            c->dh[n] = dh;
        }
    }
}

Stats analyse(double *obs, int n)
{
    Stats s;
    
    double sum_obs = 0.0;
    double sum_obs2 = 0.0;

    for (int i = 0; i < n; i++) {
        sum_obs += obs[i];
        sum_obs2 += obs[i]*obs[i];
    }

    s.mean = sum_obs/n;
    s.std = sqrt((sum_obs2/n - s.mean*s.mean)/n);
    
    s.tau = tau_int(obs, &s.M);
    s.dtau = sqrt((4.0*s.M + 2.0)/n) * s.tau;
    s.err = s.std * sqrt(2.0*s.tau);
    
    return s;
}

// integrated autocorrelation time from Joseph
double covariance(double *obs, int a, double obs_avg)
{
    double sum = 0.0;
    for (int i = 0; i < (NTRAJ-a); i++)
        sum += (obs[i] - obs_avg)*(obs[i+a] - obs_avg);
    return sum/(NTRAJ-a);
}

double tau_int(double *obs, int *mp)
{
    double obs_avg = 0.0;
    for (int i = 0; i < NTRAJ; i++)
        obs_avg += obs[i];
    obs_avg /= NTRAJ;

    double gamma0 = covariance(obs, 0, obs_avg);
    double tau = 0.5;
    int m = *mp;
    for (m = 1; m < NTRAJ; m++) {
        tau += covariance(obs, m, obs_avg)/gamma0;
        if (m >= 4.0*tau + 1.0)
            break;
    }
    *mp = m;

    return tau;
}

void print_obs(const char *name, Stats s)
{
    printf("%s: %.8f ± (naive) %.8f ± (autocorr.) %.8f\n"
            "  t_int: %.8f ± %.8f\n", 
            name, s.mean, s.std, s.err, s.tau, s.dtau);
}

void histogram(double *obs, int n, 
        int nbin, double min, 
        double max, const char *fout)
{
    FILE *out = fopen(fout, "w");

    int *num = calloc(nbin, sizeof *num);
    double w = (max-min)/nbin;

    for (int i = 0; i < n; i++) {
        int b = (int)floor((obs[i] - min)/w);
        if (b < 0 || b >= nbin) {
            continue;
        }
        num[b]++;
    }
   
    for (int i = 0; i < nbin; i++) {
        fprintf(out, "%.4f\n", num[i]/(w*n));
    }

    free(num);
    fclose(out);
}

void bin_histogram(double *obs, int n, 
        int wbin, double min, 
        double max, const char *fout)
{
    int nbin = n/wbin;
    double *b_avg = malloc(nbin * (sizeof *b_avg));
    for (int i = 0; i < nbin; i++) {
        double sum = 0.0;
        for (int j = 0; j < wbin; j++)
            sum += obs[i*wbin + j];
        b_avg[i] = sum/wbin;
    }
    histogram(b_avg, nbin, 100, min, max, fout);
    free(b_avg);
}
