/**
 * Author: Cole Barfoot
 * Date: 02-10-2026
 *
 * Description:
 **/

#include "src/types.h"
#include "src/rng.h"
#include "src/dynamics.h"
#include "src/fft.h"
#include "src/analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

// lattice 
#define N 32

// monte carlo settings
#define NTHERM 10000
#define NTRAJ (int)1e6

// histogram settings
#define NBINS 100
#define XMIN (-5.0)
#define XMAX ( 5.0)

int main(void)
{
    seed_rng();

    // set simulation params
    QMParams qm_pm = { .omega2 = 1.0 };
    set_md(10, 0.2);
    Params pm = set_params(N, NTHERM, NTRAJ, NBINS, XMIN, XMAX);

    // initialise fourier transforms
    phase_init(N);
    test_ft(N);
    
    // allocate memory for observables
    Obs o = obs_alloc(pm);
    Obs o_fa = obs_alloc(pm);

    // initialise hmc at origin
    Mat x0 = mat_alloc(1, N);
    
    // test integrators
    reversibility(x0, PLAIN_QM, &qm_pm);
    reversibility(x0, FA_QM, &qm_pm);

    // run hmc without fourier acceleration
    run_hmc(pm, x0, &o, PLAIN_QM, &qm_pm);
   
    // output observables data
    printf("observables: \n");
    print_obs(NTRAJ, &o); 
    // naive error of the mean (ignores autocorrelation)
    for (int i = 0; i <= N; i++)
        o.g_err[i] = sqrt((o.g2[i] - o.g[i]*o.g[i])/(NTRAJ-1));
    cmplx *hist_cols[1] = { o.x_hist.hist }; 
    write_data("data/qm_hmc_x.dat", NBINS, 1, hist_cols);
    cmplx *g_cols[2] = { o.g, o.g_err };
    write_data("data/qm_hmc_g.dat", N+1, 2, g_cols);
    
    // run hmc with fourier acceleration
    run_hmc(pm, x0, &o_fa, FA_QM, &qm_pm);
    
    // output fourier accelerated observables data
    printf("fourier accelerated observables: \n");
    print_obs(NTRAJ, &o_fa);
    // naive error of the mean (ignores autocorrelation)
    for (int i = 0; i <= N; i++)
        o_fa.g_err[i] = sqrt((o_fa.g2[i] - o_fa.g[i]*o_fa.g[i])/(NTRAJ-1));
    cmplx *fa_hist_cols[1] = { o_fa.x_hist.hist }; 
    write_data("data/qm_fa_hmc_x.dat", NBINS, 1, fa_hist_cols);
    cmplx *fa_g_cols[2] = { o_fa.g, o_fa.g_err };
    write_data("data/qm_fa_hmc_g.dat", N+1, 2, fa_g_cols);
    
    // free allocated memory
    obs_free(&o);
    obs_free(&o_fa);

    return 0;
}
