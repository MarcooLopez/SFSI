#include "SFSI.h"
//#include "utils.c"

//====================================================================
// Calculates the sample mean and standard deviation of xj (j=1,...p)
//====================================================================
void get_mean(int n, int p, double *X,
              double *mx  // output: sum of xj
             )
{
  long long i;

  for(i=0; i<p; i++){
    mx[i] = dsum(n, X + n*i)/(double)n;
  }
}

//====================================================================

void get_sd(int n, int p, double *X,
            double *mx,    // input: mean of xj
            double *sdx    // output: standard deviation of xj
           )
{
  long long i;
  int inc1 = 1;
  double a = 1/((double)n -1); // Division in the sample estimate

  if(mx == NULL){
    //Rprintf(" No mean is provided, it will be assumed to be zero\n");
    // Euclidean norm DNRM2 := sqrt( x'*x )
    for(i=0; i<p; i++){
      sdx[i] = sqrt(a)*F77_NAME(dnrm2)(&n, X + n*i, &inc1);
    }

  }else{
    for(i=0; i<p; i++){
      sdx[i] = sqrt(a)*sqrt(F77_NAME(ddot)(&n,
                                   X + n*i, &inc1,
                                   X + n*i, &inc1)-(double)n*pow(mx[i],2));
    }
  }
}

//====================================================================
// Calculates the R2 between the p features of matrix X (n x p)
// Full R2 matrix is a symmetric p x p matrix. Only the lower-triangular
// matrix below diagonal is returned. The resulting vector will contain
// p x (p-1)/2 entries and is formed by stacking columns of the R2 matrix
//====================================================================
void get_R2(int n, int p, double *X, float *LD,
            int centered, int scaled)
{
  long long i, j, cont;
  //double one = 1;
  double a = 1/((double)n -1);  // Division in the sample estimate

  double *Xtx = (double *) R_alloc(p, sizeof(double));  // crossprod

  cont = 0;
  if(centered && scaled){
    // Loop below diagonal
    for(j=0; j<p-1; j++){
      // Correlation between feature j and the next ones j+1,j+2...,p
      // given by the crossprod of A = X[,(j+1):p] and vector x = X[,j]
      matrix_vector_product(n,
                            p-j-1,        // ncols of A
                            &a,
                            X + n*(j+1),  // matrix A
                            X + n*j,      // vector x
                            1,            // increment
                            Xtx,  // use the slots j+1, j+2, ...
                            1             // A is transpose
                           );

      for(i=j+1; i<p; i++){
        LD[cont++] = (float)pow(Xtx[i-j-1],2);
      }
    }

  }else{
    double *mx = (double *) R_alloc(p, sizeof(double));
    double *sdx = (double *) R_alloc(p, sizeof(double));  // standard deviation

    if(centered){
      dsetvalue(p, mx, 0);
      get_sd(n, p, X, NULL, sdx);
    }else{
      get_mean(n, p, X, mx);
      get_sd(n, p, X, mx, sdx);
    }

    for(j=0; j<p-1; j++){
      // Correlation between feature j and the next ones j+1,j+2...,p
      // given by the crossprod of A = X[,(j+1):p] and vector x = X[,j]
      matrix_vector_product(n, p-j-1, &a,
                            X + n*(j+1),
                            X + n*j, 1, Xtx, 1);

      for(i=j+1; i<p; i++){
        LD[cont++] = (float)pow((Xtx[i-j-1]-a*n*mx[i]*mx[j])/(sdx[i]*sdx[j]),2);
      }
    }
  }
}

//====================================================================

void get_connection(int p, float *LD, bool *A, double thr,
                    int useDist, double *pos, double dmax)
{
  long long i, j, cont;
  int flag;

  cont = 0;
  // Loop on and below diagonal
  for(j=0; j<p-1; j++){
    A[cont++] = 1;  // A[i,i]
    for(i=j+1; i<p; i++){
      flag = ftri_ij_nodiag2(p, LD, i, j, 1) >= thr; // R2 >= thr
      if(useDist){
        flag = flag*(fabs(pos[i]-pos[j]) <= dmax);
      }
      A[cont++] = flag;  // A[i,j]
    }
  }
  A[cont] = 1;  // A[p,p]
}

//====================================================================
//====================================================================

SEXP R_prune(SEXP X_,
             SEXP alpha_,
             SEXP pos_,  // Position in bp
             SEXP dmax_, // Maximum distance (bp)
             SEXP centered_,
             SEXP scaled_,
             SEXP verbose_
           )
{
    long long i, j;
    int flag, keep, ndrop;

    int n = Rf_nrows(X_);
    int p = Rf_ncols(X_);
    int useDist = Rf_isNull(pos_) ? 0 : 1;
    int nalpha = Rf_length(alpha_);
    double dmax = NUMERIC_VALUE(dmax_);
    int centered = asLogical(centered_);
    int scaled = asLogical(scaled_);
    int verbose = INTEGER_VALUE(verbose_);

    PROTECT(X_ = AS_NUMERIC(X_));
    double *X = NUMERIC_POINTER(X_);

    PROTECT(pos_ = AS_NUMERIC(pos_));
    double *pos = NUMERIC_POINTER(pos_);

    PROTECT(alpha_ = AS_NUMERIC(alpha_));
    double *alpha = NUMERIC_POINTER(alpha_);

    // R2 matrix, only below diagonal values
    float *LD = (float *) R_alloc((long long)p*(p-1)/2, sizeof(float));
    // Connection matrix, only on and below diagonal values
    bool *A = (bool *) R_alloc((long long)p*(p+1)/2, sizeof(bool));
    int *remain = (int *) R_alloc(p, sizeof(int));
    int *remain0 = (int *) R_alloc(p, sizeof(int));
    int *connection = (int *) R_alloc(p, sizeof(int));
    int *drop = (int *) R_alloc(p, sizeof(int));

    // Get connection using the R2
    if(verbose){
      Rprintf(" Pruning of a matrix with n = %d subjects and p = %d features\n",n,p);
      Rprintf(" Obtaining R-squared between features, %lld pairwise values ...\n",(long long)p*(p-1)/2);
    }
    get_R2(n, p, X, LD, centered, scaled);

    // Output objects
    SEXP pruneIn_ = NULL;
    if(nalpha == 1){
      pruneIn_ = PROTECT(Rf_allocVector(LGLSXP, p));
    }else{
      pruneIn_ = PROTECT(Rf_allocMatrix(LGLSXP, p, nalpha));
    }
    int *pruneIn = INTEGER_POINTER(pruneIn_);

    int nrem, step, nin, nout;
    long long k;
    double r0;
    if(verbose){
      Rprintf(" Obtaining groups sharing a R-squared >= threshold");
      if(useDist){
        Rprintf(" and a distance D <= %.2f ...\n",dmax);
      }else{
        Rprintf(" ...\n");
      }
    }

    // Loop over the R-squared threshold values
    for(k=0; k<nalpha; k++)
    {
      // Initialize the column k to 0 = FALSE
      isetvalue(p, pruneIn + p*k, 0);
      r0 = alpha[k];

      if(verbose){
        Rprintf(" [%3d] R-squared >= %.4f\n",(int)k+1,r0);
      }
      get_connection(p, LD, A, r0, useDist, pos, dmax);

      // Set some initial values
      nrem = p;
      step = 0;
      nin = 0;
      nout = 0;
      isetvalue(p, connection, 0);
      isetvalueseq(p, remain, 0);

      // Get connections summing by column across rows
      for(j=0; j<p; j++){
        for(i=0; i<p; i++){
          if(btri_ij_diag2(p, A, i, j)){
            connection[j]++;
          }
        }

        if(connection[j]==1){  // Subjects with no initial connections
          pruneIn[p*k + j] = 1;
          drop[nin] = j;
          nin++;
        }
      }
      if(nin > 0){
        step++;
        if(verbose>1){
          Rprintf("  -------------------------------------------------------------\n");
          Rprintf("   [%4d] IN: n=%5d. %3d conn. %5d IN, %5d OUT, %5d Rem\n",
                  step,nin,0,nin,nout,p-nin-nout);
        }
        reduce_vector_integer(nrem, remain, nin, drop);
        reduce_vector_integer(nrem, connection, nin, drop);
        nrem-=nin;
      }

      memcpy(remain0, remain, nrem*sizeof(int));
      flag = nrem > 0;
      while(flag){
          step++;
          keep = imax_integer(nrem, connection); // Index with maximum connection
          if(connection[keep] > 1){  // It has connection with itself and others
            pruneIn[p*k + remain[keep]] = 1;
            nin++;

            // Check the connections with the selected one to drop
            ndrop = 0;
            for(j=0; j<nrem; j++){
              // looking at A[remain[j],remain[keep]]
              // A[p*(long long)remain[keep] + (long long)remain[j]]
              if(btri_ij_diag2(p,A,remain[j],remain[keep])){
                 drop[ndrop++] = j;
                 if(j != keep){
                   nout++;
                 }
              }
            }

            if(verbose>1){
              Rprintf("  -------------------------------------------------------------\n");
              //Rprintf("   [%4d] IN: i=%5d. Conn=%3d. nIN=%5d. nOUT=%5d. nRem=%5d\n",
              Rprintf("   [%4d] IN: i=%5d. %3d conn. %5d IN, %5d OUT, %5d Rem\n",
                       step,remain[keep]+1,connection[keep]-1,nin,nout,p-nin-nout);
            }

            // Update current conections by sustracting connection with the ones to be dropped
            reduce_vector_integer(nrem, remain0, ndrop, drop);
            reduce_vector_integer(nrem, connection, ndrop, drop);
            nrem -= ndrop;
            for(i=0; i<ndrop; i++){
              for(j=0; j<nrem; j++){
                // A[p*(long long)remain[drop[i]]+(long long)remain0[j]]
                if(btri_ij_diag2(p,A,remain0[j],remain[drop[i]])){
                  connection[j]--;
                }
              }
            }
            memcpy(remain, remain0, nrem*sizeof(int));
            flag = nrem > 0;

          }else{  // Pass all the remaining entries to pruneIn
            for(i=0; i<nrem; i++){
              pruneIn[p*k + remain[i]] = 1;
              nin++;
            }
            if(verbose>1){
              Rprintf("  -------------------------------------------------------------\n");
              Rprintf("   [%4d] IN: n=%5d. %3d conn. %5d IN, %5d OUT, %5d Rem\n",
                       step,nrem,connection[keep]-1,nin,nout,p-nin-nout);
            }
            flag = 0;
          }
      }
      if(verbose>1){
        Rprintf("  -------------------------------------------------------------\n");
      }
      if(verbose){
        Rprintf("      - N pruned-in = %d\n",nin);
        Rprintf("      - N pruned-out = %d\n",nout);
      }
    }
    if(verbose){
      Rprintf(" Done!\n");
    }

    UNPROTECT(4);

    return(pruneIn_);
}
