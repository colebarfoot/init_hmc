#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>

int main(void)
{
    int iter;
    int niter = 1000000;
    int naccept;
    double step_size = 0.5e0;
    double x, backup_x, dx;
    double action_init, action_fin;
    double metropolis;

    srand((unsigned)time(NULL)); //seed for the random number generator

    /* set initial config */
    x = 0e0; //take x^(0) = 0
    naccept = 0; //counts how many times new config is accepted

    /* main loop */
    for(iter=1; iter<niter+1; iter++){
        //iter --> k; niter --> n
        
        backup_x = x;
        action_init = 0.5e0*x*x; //S(x^(k)) is Gaussian

        dx = (double)rand()/RAND_MAX; //generate a random variation in [0, 1] 
        dx = (dx-0.5e0)*step_size*2e0; //get dx in [-c, c]
        /* note:
         * map [0,1] to any interval [a,b] by
         *      y = a + x*(b-a)
         * setting a = -b gives
         *      y = 2b*(x-0.5)
         * as above...
         * inverse operation is
         *      y = (y/2c) + 0.5
         */
        x = x+dx;
        action_fin = 0.5e0*x*x; //S(x')

        /* metropolis test */
        metropolis = (double)rand()/RAND_MAX;
        if(exp(action_init-action_fin) > metropolis)
            naccept++;
        else 
            x = backup_x;

        /* data output */
        printf("%f\n", x);
    }
}
