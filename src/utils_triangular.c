#include "SFSI.h"

//====================================================================
//    Retrieve the element A[i,j] from a matrix A (n x n) that is stored
//    as a triangular (uplo='upper' or uplo='lower') matrix stacked
//    row-wise (byrow=TRUE) or column-wise (byrow=FALSE).
//    It is assumed that A is symmetric, therefore A[i,j] = A[j,i]
//
//    'tri_ij_diag1' and 'tri_ij_nodiag1' works for cases
//    (uplo='upper')&(byrow=FALSE) or (uplo='lower')&(byrow=TRUE)
//
//    'tri_ij_diag2' and 'tri_ij_nodiag2' works for cases
//    (uplo='upper')&(byrow=TRUE) or (uplo='lower')&(byrow=FALSE)
//====================================================================
double dtri_ij_diag1(int n, double *A, long long i, long long j)
{
  if(i <= j){
    return(A[j*(j+1)/2 + i]);
  }else{
    return(A[i*(i+1)/2 + j]);
  }
}

//====================================================================

double dtri_ij_nodiag1(int n, double *A, long long i, long long j, double dii)
{
  if(i < j){
    return(A[j*(j-1)/2 + i]);
  }else{
    if(i > j){
      return(A[i*(i-1)/2 + j]);
    }else{
      return(dii);
    }
  }
}

//====================================================================

double dtri_ij_diag2(int n, double *A, long long i, long long j)
{
  if(i >= j){
    return(A[n*j - j*(j-1)/2 + i - j]);
  }else{
    return(A[n*i - i*(i-1)/2 + j - i]);
  }
}

bool btri_ij_diag2(int n, bool *A, long long i, long long j)
{
  if(i >= j){
    return(A[n*j - j*(j-1)/2 + i - j]);
  }else{
    return(A[n*i - i*(i-1)/2 + j - i]);
  }
}

//====================================================================

double dtri_ij_nodiag2(int n, double *A, long long i, long long j, double dii)
{
  if(i > j){
    return(A[n*j - j*(j+1)/2 + i - j - 1]);
  }else{
    if(i < j){
      return(A[n*i - i*(i+1)/2 + j - i - 1]);
    }else{
      return(dii);
    }
  }
}

float ftri_ij_nodiag2(int n, float *A, long long i, long long j, float dii)
{
  if(i > j){
    return(A[n*j - j*(j+1)/2 + i - j - 1]);
  }else{
    if(i < j){
      return(A[n*i - i*(i+1)/2 + j - i - 1]);
    }else{
      return(dii);
    }
  }
}
