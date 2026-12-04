#ifndef MODELS_H
#define MODELS_H

#include "types.h"
#include "matrix.h"

typedef struct {
    void (*traj)(Mat, Mat, MolDyn);
    double (*ham)(Mat, Mat);
    void (*sample)(Mat);
} Method;

typedef enum {
    PLAIN_QM,
    FA_QM,
    PLAIN_SPIN,
    FA_SPIN
} ModelType;

// ----- plain qm -----
void plain_qm_traj(Mat x, Mat p, MolDyn md);
double plain_qm_ham(Mat x, Mat p);
void plain_qm_sample(Mat p);

// ----- fa qm -----
void fa_qm_traj(Mat x, Mat p, MolDyn md);
double fa_qm_ham(Mat x, Mat p);
void fa_qm_sample(Mat p);

// ----- plain spin -----
void plain_spin_traj(Mat x, Mat p, MolDyn md);
double plain_spin_ham(Mat x, Mat p);
void plain_spin_sample(Mat p);

// ----- fa spin -----
void fa_spin_traj(Mat x, Mat p, MolDyn md);
double fa_spin_ham(Mat x, Mat p);
void fa_spin_sample(Mat p);

#endif
