#include <stdio.h>
#include "matrix.h"

void print_mat(int n, cmplx (*A)[n], int width)
{
    if (!n) { 
        printf("[]\n"); 
        return; 
    }
    char buf[64];
    for (int i = 0; i < n; i++) {
        printf(i == 0 ? "[ " : "  ");
        for (int j = 0; j < n; j++) {
            snprintf(buf, sizeof buf, "%.3f%+.3fi", creal(A[i][j]), cimag(A[i][j]));
            printf("%*s,", width, buf);
        }
        i == (n-1) ? printf(" ]\n") : printf("\n");
    }
}

void mat_add(int n, cmplx (*C)[n], cmplx (*A)[n], cmplx (*B)[n])
{
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            C[i][j] = A[i][j] + B[i][j];
}

void mat_mul(int n, cmplx (*C)[n], cmplx (*A)[n], cmplx (*B)[n])
{
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            cmplx sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += A[i][k] * B[k][j];
            C[i][j] = sum;
        }
    }
}

void mat_scale(int n, cmplx (*B)[n], cmplx z, cmplx(*A)[n])
{
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            B[i][j] = z * A[i][j];
}

void mat_scale_inplace(int n, cmplx z, cmplx (*A)[n])
{
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            A[i][j] *= z;
}

void mat_trans(int n, cmplx (*A_T)[n], cmplx (*A)[n])
{
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            A_T[i][j] = A[j][i];
            A_T[j][i] = A[i][j];
        }
    }
}

void mat_conj(int n, cmplx (*A_st)[n], cmplx (*A)[n])
{
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            A_st[i][j] = conj(A[i][j]);
}

void mat_dagg(int n, cmplx (*A_dagg)[n], cmplx (*A)[n])
{
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            A_dagg[i][j] = conj(A[j][i]);
            A_dagg[j][i] = conj(A[i][j]);
        }
    }
}

cmplx mat_tr(int n, cmplx (*A)[n])
{
    cmplx sum = 0.0;
    for (int i = 0; i < n; i++)
        sum += A[i][i];
    return sum;
}

