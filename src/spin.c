#include "types.h"
#include "matrix.h"
#include "models.h"

void plain_spin_traj(Mat x, Mat p, MolDyn md)
{
    
}

double plain_spin_ham(Mat x, Mat p)
{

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
}

void fa_spin_sample(Mat p)
{
}

void fa_spin_force(Mat force, Mat p)
{
}
