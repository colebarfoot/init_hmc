/**
 * Author: Cole Barfoot
 * Date: 02-10-2026
 *
 * Description:
 **/

#include "consts.h"
#include "types.h"
#include "dynamics.h"
#include "fft.h"
#include "analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

int main(void)
{
    // initialise rng
    long seed = time(NULL);
    srand48(seed);
    printf("rng seed: %ld\n", seed);
    
    // set simulation params
    set_omega2(0.1);
    set_md(10, 0.4);

    // initialise fourier transforms
    phase_init(N);
    test_ft(N);
    
    // allocate memory for observables
    Obs o = obs_alloc();
    Obs o_fa = obs_alloc();

    // initialise hmc at origin
    double x0[N];
    memset(x0, 0, sizeof x0);
    
    // test integrators
    reversibility(x0, PLAIN_HMC);
    reversibility(x0, FA_HMC);

    // run hmc without fourier acceleration
    run_hmc(x0, &o, PLAIN_HMC);
   
    // output observables data
    printf("observables: \n");
    print_obs(&o); 
    // naive error of the mean (ignores autocorrelation)
    for (int i = 0; i <= N; i++)
        o.g_err[i] = sqrt((o.g2[i] - o.g[i]*o.g[i])/(NTRAJ-1));
    double *hist_cols[1] = { o.x_hist.hist }; 
    write_data("qm_hmc_x.dat", NBINS, 1, hist_cols);
    double *g_cols[2] = { o.g, o.g_err };
    write_data("qm_hmc_g.dat", N+1, 2, g_cols);
    
    // run hmc with fourier acceleration
    run_hmc(x0, &o_fa, FA_HMC);
    
    // output fourier accelerated observables data
    printf("fourier accelerated observables: \n");
    print_obs(&o_fa);
    // naive error of the mean (ignores autocorrelation)
    for (int i = 0; i <= N; i++)
        o_fa.g_err[i] = sqrt((o_fa.g2[i] - o_fa.g[i]*o_fa.g[i])/(NTRAJ-1));
    double *fa_hist_cols[1] = { o_fa.x_hist.hist }; 
    write_data("qm_fa_hmc_x.dat", NBINS, 1, fa_hist_cols);
    double *fa_g_cols[2] = { o_fa.g, o_fa.g_err };
    write_data("qm_fa_hmc_g.dat", N+1, 2, fa_g_cols);
    
    // free allocated memory
    obs_free(&o);
    obs_free(&o_fa);

    return 0;
}
