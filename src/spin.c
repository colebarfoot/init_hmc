#include "types.h"
#include "matrix.h"
#include "models.h"

static double beta;

void plain_spin_traj(Mat x, Mat p, MolDyn md)
{
    
}

double plain_spin_ham(Mat x, Mat p)
{
    return 0.0;
}

void plain_spin_sample(Mat p)
{

}

static void plain_spin_force(Mat x, Mat p)
{
    double u2 = 0.0;
    double u3 = 0.0;

    for (int i = 0; i < 3; i++) {
        u2 += x.data[i*x.cols] + x.data[i*x.cols + 1];
        u3 += x.data[i*x.cols] + x.data[i*x.cols + 2];
    }
    
}

// ----- fa spin -----

void fa_spin_traj(Mat x, Mat p, MolDyn md)
{
}

double fa_spin_ham(Mat x, Mat p)
{
    return 0.0;
}

void fa_spin_sample(Mat p)
{
}

void fa_spin_force(Mat force, Mat p)
{
}

void spin_set_params(const void *params)
{
    const SpinParams *sp = params;
    beta = sp->beta;
}
