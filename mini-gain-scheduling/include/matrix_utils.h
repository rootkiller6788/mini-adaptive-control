#ifndef MATRIX_UTILS_H
#define MATRIX_UTILS_H

#include <stddef.h>

/* Matrix utility functions for internal use */
void mat_zero(double *A, int rows, int cols);
void mat_eye(double *A, int n);
void mat_copy(const double *src, double *dst, int rows, int cols);
void mat_add(const double *A, const double *B, double *C, int rows, int cols);
void mat_sub(const double *A, const double *B, double *C, int rows, int cols);
void mat_mul(const double *A, const double *B, double *C, int m, int k, int n);
void mat_transpose(const double *A, double *AT, int rows, int cols);
void mat_scale(double *A, double alpha, int rows, int cols);
double mat_norm_fro(const double *A, int rows, int cols);
double mat_norm_inf(const double *A, int rows, int cols);
double mat_dot(const double *a, const double *b, int n);
double mat_norm2(const double *v, int n);
int mat_cholesky(const double *A, double *L, int n);
int mat_solve_tri_lower(const double *L, const double *b, double *x, int n);
int mat_solve_tri_upper(const double *U, const double *b, double *x, int n);
int mat_solve_cholesky(const double *A, const double *b, double *x, int n);
int mat_solve_lu(const double *A, const double *b, double *x, int n);
double mat_det_2x2(const double *A);
double mat_det_3x3(const double *A);
int mat_inv_2x2(const double *A, double *Ainv);
int mat_inv_3x3(const double *A, double *Ainv);
void mat_kronecker(const double *A, const double *B, double *K, int ma, int na, int mb, int nb);
void mat_lyap_direct(const double *A, const double *Q, double *P, int n);
int mat_eig_sym_2x2(const double *A, double *eigvals);
int mat_eig_sym_jacobi(const double *A, double *eigvals, double *eigvecs, int n, int max_iter, double tol);
void mat_hessenberg(const double *A, double *H, double *Q, int n);
int mat_qr_decomp(const double *A, double *Q, double *R, int m, int n);
int mat_qr_eigenvalues(const double *A, double *eig_real, double *eig_imag, int n, int max_iter);
int mat_schur_decomp(const double *A, double *T, double *U, int n, int max_iter);
int mat_expm_scaling_squaring(const double *A, double *F, int n, double tol);
int mat_sylvester(const double *A, const double *B, const double *C, double *X, int m, int n);
double mat_cond_number(const double *A, int n);
int mat_are_schur(const double *A, const double *B, const double *Q, const double *Rinv, double *X, int n, int m);

#endif /* MATRIX_UTILS_H */