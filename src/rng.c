#include "rng.h"
#include <stdlib.h>
#include <math.h>

// ----- rng -----

// gaussian random number generator
// using box muller algorithm
void box_muller(double *p, double *q)
{
    double r, s;

    // uniform random numbers in (0,1]
    r = 1.0 - drand48();
    s = 1.0 - drand48();

    // gaussian random numbers 
    // with weights proportional to e^{-p^2/2} and e^{-q^2/2}
    *p = sqrt(-2.0*log(r)) * sin(2.0*M_PI*s);
    *q = sqrt(-2.0*log(r)) * cos(2.0*M_PI*s);
}
