#ifndef RNG_H
#define RNG_H

void seed_rng(void);
void box_muller(double *p, double *q);
double rand_metropolis(void);

#endif
