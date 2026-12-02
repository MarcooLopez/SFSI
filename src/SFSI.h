#ifndef  USE_FC_LEN_T
# define USE_FC_LEN_T
#endif
#include <R.h>
#include <stdio.h>
#include <Rmath.h>
#include <Rinternals.h>
#include <Rdefines.h>
#include <string.h>
#include <stdbool.h>
#include <R_ext/Lapack.h>
#include <Rconfig.h>
#ifndef FCONE
# define FCONE
#endif

void dsetvalue(int n, double *x, double value);
void isetvalue(int n, int *x, int value);
void isetvalueseq(int n, int *x, int a);
void daxpy_set(int n, double *a, double *dx, int *ix, double *dy, int *iy);
double dsum(int n, double *dx);
double ddot3(int n, double *dx1, double *dx2, double *dx3);
double ddot4(int n, double *dx1, double *dx2, double *dx3, double *dx4);
double ddot5(int n, double *dx1, double *dx2, double *dx3, double *dx4, double *dx5);
double soft_threshold(double z, double penalty);
int imax_integer(int n, int *x);
void matrix_vector_product(int nrow,
                           int ncol,
                           double *a,
                           double *A,
                           double *x,
                           int incx,
                           double *y,
                           int transpose);
void crossproduct(int nrow, int ncolA, int ncolB,
                  double *A, double *B, double *C);
void tcrossproduct(int nrowA, int ncol, int nrowB,
                   double *A, double *B, double *C);
void tcrossproduct_tri(int n, double *A, double *B, double *C);
void crossproduct_scale(int nrow, int ncolA, int ncolB,
                        double *A, double *d, double *B,
                        double *C, double *work);
void tcrossproduct_scale(int nrowA, int ncol, int nrowB,
                         double *A, double *d, double *B,
                         double *C, double *work);
void slice_matrix(int nrow, double *A, double *x,
                  int n, int *index,
                  int k, int margin);
void resize_matrix(int nrow, int ncol, int nrownew, int ncolnew, double *A);
void backsolvet(int n, double *A, double *b);
void backsolve(int n, double *A, double *b);
void update_chol(int n, double *A, int nR, double *R,
                 int k, int *index, double *eps,
                 double *work, int *info);
void invert_matrix(int n, double *A, double *Ainv,
                   double *eps, double *work, int *info);
void matrix_vector_product_subset(int nrow,
                                  int ncol,
                                  double *A,
                                  double *x,
                                  double *y,
                                  int nirow, int *irow,
                                  int nicol, int *icol,
                                  int transpose,
                                  double *work);
void append_to_sorted_vector_integer(int n,
                                     int *v,
                                     int k,
                                     int *values);
void reduce_vector_integer(int n,
                           int *v,
                           int k,
                           int *index);
float ftri_ij_nodiag2(int n, float *A, long long i, long long j, float dii);
bool btri_ij_diag2(int n, bool *A, long long i, long long j);
