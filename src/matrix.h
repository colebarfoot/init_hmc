#ifndef MATRIX_H
#define MATRIX_H

#include "types.h"

typedef struct {
    int rows, cols;
    cmplx *data;
} Mat;

static inline cmplx *mat_at(Mat m, int i, int j) { return &m.data[i*m.cols + j]; }

Mat mat_alloc(int rows, int cols);
void mat_free(Mat *m);

void mat_add(Mat C, Mat A, Mat B);
void mat_sub(Mat C, Mat A, Mat B);
void mat_abs_diff(Mat C, Mat A, Mat B);
void mat_mul(Mat C, Mat A, Mat B);
void scalar_mat_mul(cmplx z, Mat A);
void mat_dagg(Mat B, Mat A);

double mat_avg(Mat A);

void mat_cpy(Mat B, Mat A);
void print_mat(Mat A);

#endif
