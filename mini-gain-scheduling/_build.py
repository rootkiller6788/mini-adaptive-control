#!/usr/bin/env python3
"""Generate all source files for mini-gain-scheduling."""
import os, sys

def w(path, content):
    d = os.path.dirname(path)
    if d: os.makedirs(d, exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        f.write(content)
    n = len(content.split('\n'))
    print(f"  {path}: {n} lines")

SRC = os.path.dirname(os.path.abspath(__file__))
os.chdir(SRC)

# ============================================================
# src/matrix_utils.c
# ============================================================
w("src/matrix_utils.c", r'''/**
 * @file matrix_utils.c
 * @brief Matrix utility implementations for gain scheduling
 *
 * Provides the numerical linear algebra foundation: matrix arithmetic,
 * factorizations (Cholesky, LU, QR), eigenvalue computation (Jacobi,
 * QR algorithm, Schur decomposition), matrix exponential, and the
 * algebraic Riccati equation solver via the Schur vector method.
 *
 * L3: Mathematical structures — matrix types and operations
 * L5: Algorithms — QR, Schur, eigenvalues, matrix exponentials
 *
 * All implementations use double-precision floating point.
 */

#include <math.h>
#include <string.h>
#include <stdlib.h>
#include "matrix_utils.h"

#define MAT_EPS 1e-12
#define MAT_MAX_ITER 100

/* ──── Basic Matrix Operations ──── */

void mat_zero(double *A, int rows, int cols) {
    if (!A || rows <= 0 || cols <= 0) return;
    memset(A, 0, (size_t)(rows * cols) * sizeof(double));
}

void mat_eye(double *A, int n) {
    if (!A || n <= 0) return;
    mat_zero(A, n, n);
    for (int i = 0; i < n; i++) A[i * n + i] = 1.0;
}

void mat_copy(const double *src, double *dst, int rows, int cols) {
    if (!src || !dst || rows <= 0 || cols <= 0) return;
    memcpy(dst, src, (size_t)(rows * cols) * sizeof(double));
}

void mat_add(const double *A, const double *B, double *C, int rows, int cols) {
    if (!A || !B || !C) return;
    int n = rows * cols;
    for (int i = 0; i < n; i++) C[i] = A[i] + B[i];
}

void mat_sub(const double *A, const double *B, double *C, int rows, int cols) {
    if (!A || !B || !C) return;
    int n = rows * cols;
    for (int i = 0; i < n; i++) C[i] = A[i] - B[i];
}

void mat_mul(const double *A, const double *B, double *C, int m, int k, int n) {
    if (!A || !B || !C || m <= 0 || k <= 0 || n <= 0) return;
    mat_zero(C, m, n);
    for (int i = 0; i < m; i++) {
        for (int p = 0; p < k; p++) {
            double aik = A[i * k + p];
            if (fabs(aik) < MAT_EPS) continue;
            for (int j = 0; j < n; j++) {
                C[i * n + j] += aik * B[p * n + j];
            }
        }
    }
}

void mat_transpose(const double *A, double *AT, int rows, int cols) {
    if (!A || !AT) return;
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            AT[j * rows + i] = A[i * cols + j];
}

void mat_scale(double *A, double alpha, int rows, int cols) {
    if (!A) return;
    int n = rows * cols;
    for (int i = 0; i < n; i++) A[i] *= alpha;
}

double mat_norm_fro(const double *A, int rows, int cols) {
    if (!A) return 0.0;
    double sum = 0.0;
    int n = rows * cols;
    for (int i = 0; i < n; i++) sum += A[i] * A[i];
    return sqrt(sum);
}

double mat_norm_inf(const double *A, int rows, int cols) {
    if (!A) return 0.0;
    double max_row = 0.0;
    for (int i = 0; i < rows; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < cols; j++) row_sum += fabs(A[i * cols + j]);
        if (row_sum > max_row) max_row = row_sum;
    }
    return max_row;
}

double mat_dot(const double *a, const double *b, int n) {
    if (!a || !b) return 0.0;
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

double mat_norm2(const double *v, int n) {
    return sqrt(mat_dot(v, v, n));
}

/* ──── Cholesky Decomposition ──── */

int mat_cholesky(const double *A, double *L, int n) {
    if (!A || !L || n <= 0) return -1;
    mat_zero(L, n, n);
    for (int j = 0; j < n; j++) {
        double s = 0.0;
        for (int k = 0; k < j; k++) {
            double ljk = L[j * n + k];
            s += ljk * ljk;
        }
        double diag = A[j * n + j] - s;
        if (diag <= MAT_EPS) return -1;
        L[j * n + j] = sqrt(diag);
        for (int i = j + 1; i < n; i++) {
            s = 0.0;
            for (int k = 0; k < j; k++)
                s += L[i * n + k] * L[j * n + k];
            L[i * n + j] = (A[i * n + j] - s) / L[j * n + j];
        }
    }
    return 0;
}

int mat_solve_tri_lower(const double *L, const double *b, double *x, int n) {
    if (!L || !b || !x || n <= 0) return -1;
    for (int i = 0; i < n; i++) {
        double s = b[i];
        for (int j = 0; j < i; j++) s -= L[i * n + j] * x[j];
        if (fabs(L[i * n + i]) < MAT_EPS) return -1;
        x[i] = s / L[i * n + i];
    }
    return 0;
}

int mat_solve_tri_upper(const double *U, const double *b, double *x, int n) {
    if (!U || !b || !x || n <= 0) return -1;
    for (int i = n - 1; i >= 0; i--) {
        double s = b[i];
        for (int j = i + 1; j < n; j++) s -= U[i * n + j] * x[j];
        if (fabs(U[i * n + i]) < MAT_EPS) return -1;
        x[i] = s / U[i * n + i];
    }
    return 0;
}

int mat_solve_cholesky(const double *A, const double *b, double *x, int n) {
    if (!A || !b || !x || n <= 0) return -1;
    double L[32 * 32], y[32], U[32 * 32];
    if (mat_cholesky(A, L, n) != 0) return -1;
    if (mat_solve_tri_lower(L, b, y, n) != 0) return -1;
    mat_transpose(L, U, n, n);
    return mat_solve_tri_upper(U, y, x, n);
}

int mat_solve_lu(const double *A, const double *b, double *x, int n) {
    if (!A || !b || !x || n <= 0) return -1;
    double LU[32 * 32]; int piv[32];
    mat_copy(A, LU, n, n);
    for (int i = 0; i < n; i++) piv[i] = i;
    for (int k = 0; k < n; k++) {
        int max_row = k;
        double max_val = fabs(LU[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            if (fabs(LU[i * n + k]) > max_val) {
                max_val = fabs(LU[i * n + k]); max_row = i;
            }
        }
        if (max_val < MAT_EPS) return -1;
        if (max_row != k) {
            int tmp = piv[k]; piv[k] = piv[max_row]; piv[max_row] = tmp;
            for (int j = 0; j < n; j++) {
                double t = LU[k*n+j]; LU[k*n+j] = LU[max_row*n+j]; LU[max_row*n+j] = t;
            }
        }
        for (int i = k + 1; i < n; i++) {
            LU[i * n + k] /= LU[k * n + k];
            for (int j = k + 1; j < n; j++)
                LU[i*n + j] -= LU[i*n + k] * LU[k*n + j];
        }
    }
    double y[32];
    for (int i = 0; i < n; i++) {
        y[i] = b[piv[i]];
        for (int j = 0; j < i; j++) y[i] -= LU[i*n + j] * y[j];
    }
    return mat_solve_tri_upper(LU, y, x, n);
}

double mat_det_2x2(const double *A) {
    if (!A) return 0.0;
    return A[0]*A[3] - A[1]*A[2];
}

double mat_det_3x3(const double *A) {
    if (!A) return 0.0;
    return A[0]*(A[4]*A[8]-A[5]*A[7]) - A[1]*(A[3]*A[8]-A[5]*A[6]) + A[2]*(A[3]*A[7]-A[4]*A[6]);
}

int mat_inv_2x2(const double *A, double *Ainv) {
    if (!A || !Ainv) return -1;
    double det = mat_det_2x2(A);
    if (fabs(det) < MAT_EPS) return -1;
    double id = 1.0/det;
    Ainv[0]=A[3]*id; Ainv[1]=-A[1]*id; Ainv[2]=-A[2]*id; Ainv[3]=A[0]*id;
    return 0;
}

int mat_inv_3x3(const double *A, double *Ainv) {
    if (!A || !Ainv) return -1;
    double det = mat_det_3x3(A);
    if (fabs(det) < MAT_EPS) return -1;
    double id = 1.0/det;
    Ainv[0]=(A[4]*A[8]-A[5]*A[7])*id; Ainv[1]=(A[2]*A[7]-A[1]*A[8])*id; Ainv[2]=(A[1]*A[5]-A[2]*A[4])*id;
    Ainv[3]=(A[5]*A[6]-A[3]*A[8])*id; Ainv[4]=(A[0]*A[8]-A[2]*A[6])*id; Ainv[5]=(A[2]*A[3]-A[0]*A[5])*id;
    Ainv[6]=(A[3]*A[7]-A[4]*A[6])*id; Ainv[7]=(A[1]*A[6]-A[0]*A[7])*id; Ainv[8]=(A[0]*A[4]-A[1]*A[3])*id;
    return 0;
}

void mat_kronecker(const double *A, const double *B, double *K, int ma, int na, int mb, int nb) {
    if (!A || !B || !K) return;
    for (int i=0;i<ma;i++) for(int j=0;j<na;j++) {
        double aij=A[i*na+j];
        for(int p=0;p<mb;p++) for(int q=0;q<nb;q++)
            K[(i*mb+p)*(na*nb)+(j*nb+q)] = aij*B[p*nb+q];
    }
}

void mat_lyap_direct(const double *A, const double *Q, double *P, int n) {
    if (!A || !Q || !P || n<=0 || n>8) return;
    int n2=n*n;
    double M[64*64], I_n[64], AT[64], kron1[64*64], kron2[64*64];
    mat_zero(M,n2,n2); mat_eye(I_n,n);
    mat_transpose(A,AT,n,n);
    mat_kronecker(I_n,AT,kron1,n,n,n,n);
    mat_kronecker(AT,I_n,kron2,n,n,n,n);
    for(int i=0;i<n2*n2;i++) M[i]=kron1[i]+kron2[i];
    double b[64], x[64];
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) b[i*n+j] = -Q[i*n+j];
    if(mat_solve_lu(M,b,x,n2)==0) mat_copy(x,P,n,n);
    else mat_zero(P,n,n);
}

int mat_eig_sym_2x2(const double *A, double *eigvals) {
    if(!A||!eigvals) return -1;
    double a=A[0],b=A[1],c=A[3],tr=a+c,det=a*c-b*b;
    double disc=tr*tr-4.0*det;
    if(disc<0) disc=0;
    double sd=sqrt(disc);
    eigvals[0]=(tr+sd)*0.5; eigvals[1]=(tr-sd)*0.5;
    return 0;
}

int mat_eig_sym_jacobi(const double *A, double *eigvals, double *eigvecs,
                       int n, int max_iter, double tol) {
    if(!A||!eigvals||!eigvecs||n<=0) return -1;
    if(max_iter<=0) max_iter=MAT_MAX_ITER;
    double V[32*32]; mat_copy(A,V,n,n); mat_eye(eigvecs,n);
    for(int iter=0;iter<max_iter;iter++){
        int p=0,q=1; double max_off=0;
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
            double v=fabs(V[i*n+j]);
            if(v>max_off){max_off=v;p=i;q=j;}
        }
        if(max_off<tol) break;
        double app=V[p*n+p],aqq=V[q*n+q],apq=V[p*n+q];
        double theta=(aqq-app)/(2.0*apq);
        double t=1.0/(fabs(theta)+sqrt(1.0+theta*theta));
        if(theta<0) t=-t;
        double c=1.0/sqrt(1.0+t*t), s=c*t;
        for(int i=0;i<n;i++){
            if(i!=p&&i!=q){
                double vip=V[i*n+p],viq=V[i*n+q];
                V[i*n+p]=V[p*n+i]=c*vip-s*viq;
                V[i*n+q]=V[q*n+i]=s*vip+c*viq;
            }
        }
        V[p*n+p]=c*c*app+s*s*aqq-2.0*c*s*apq;
        V[q*n+q]=s*s*app+c*c*aqq+2.0*c*s*apq;
        V[p*n+q]=V[q*n+p]=0.0;
        for(int i=0;i<n;i++){
            double eip=eigvecs[i*n+p],eiq=eigvecs[i*n+q];
            eigvecs[i*n+p]=c*eip-s*eiq;
            eigvecs[i*n+q]=s*eip+c*eiq;
        }
    }
    for(int i=0;i<n;i++) eigvals[i]=V[i*n+i];
    return 0;
}

void mat_hessenberg(const double *A, double *H, double *Q, int n) {
    if(!A||!H||!Q||n<=0) return;
    mat_copy(A,H,n,n); mat_eye(Q,n);
    for(int k=0;k<n-2;k++){
        double x[32],alpha=0;
        for(int i=k+1;i<n;i++){x[i]=H[i*n+k];alpha+=x[i]*x[i];}
        alpha=sqrt(alpha);
        if(alpha<MAT_EPS) continue;
        double u1=x[k+1]+(x[k+1]>=0?alpha:-alpha);
        double beta=alpha*fabs(u1);
        if(beta<MAT_EPS) continue;
        double v[32]; v[k+1]=u1;
        for(int i=k+2;i<n;i++) v[i]=x[i];
        double vtv=0;
        for(int i=k+1;i<n;i++) vtv+=v[i]*v[i];
        double coeff=2.0/vtv;
        for(int j=k;j<n;j++){
            double s=0;
            for(int i=k+1;i<n;i++) s+=v[i]*H[i*n+j];
            s*=coeff;
            for(int i=k+1;i<n;i++) H[i*n+j]-=s*v[i];
        }
        for(int i=0;i<n;i++){
            double s=0;
            for(int j=k+1;j<n;j++) s+=H[i*n+j]*v[j];
            s*=coeff;
            for(int j=k+1;j<n;j++) H[i*n+j]-=s*v[j];
        }
        for(int i=0;i<n;i++){
            double s=0;
            for(int j=k+1;j<n;j++) s+=Q[i*n+j]*v[j];
            s*=coeff;
            for(int j=k+1;j<n;j++) Q[i*n+j]-=s*v[j];
        }
    }
}

int mat_qr_decomp(const double *A, double *Q, double *R, int m, int n) {
    if(!A||!Q||!R||m<=0||n<=0||m<n) return -1;
    double temp[32*32]; mat_copy(A,temp,m,n); mat_zero(R,n,n);
    for(int k=0;k<n;k++){
        double nrm=0;
        for(int i=0;i<m;i++) nrm+=temp[i*n+k]*temp[i*n+k];
        nrm=sqrt(nrm);
        if(nrm<MAT_EPS) return -1;
        R[k*n+k]=nrm;
        for(int i=0;i<m;i++) Q[i*n+k]=temp[i*n+k]/nrm;
        for(int j=k+1;j<n;j++){
            double dot=0;
            for(int i=0;i<m;i++) dot+=Q[i*n+k]*temp[i*n+j];
            R[k*n+j]=dot;
            for(int i=0;i<m;i++) temp[i*n+j]-=dot*Q[i*n+k];
        }
    }
    return 0;
}

int mat_qr_eigenvalues(const double *A, double *eig_real, double *eig_imag,
                       int n, int max_iter) {
    if(!A||!eig_real||!eig_imag||n<=0) return -1;
    if(max_iter<=0) max_iter=200;
    double H[32*32],Qh[32*32];
    mat_hessenberg(A,H,Qh,n);
    for(int iter=0;iter<max_iter;iter++){
        int all_converged=1;
        for(int i=0;i<n-1;i++){
            if(i<n-2&&fabs(H[(i+1)*n+i])>1e-10&&fabs(H[(i+2)*n+(i+1)])>1e-10){all_converged=0;i++;}
            else if(fabs(H[(i+1)*n+i])>1e-10) all_converged=0;
        }
        if(all_converged) break;
        double shift=H[(n-1)*n+(n-1)];
        for(int k=0;k<n-1;k++){
            double x=H[k*n+k]-shift,y=H[(k+1)*n+k];
            double r=sqrt(x*x+y*y);
            if(r<MAT_EPS) continue;
            double c=x/r,s=-y/r;
            for(int j=k;j<n;j++){
                double h1=H[k*n+j],h2=H[(k+1)*n+j];
                H[k*n+j]=c*h1-s*h2; H[(k+1)*n+j]=s*h1+c*h2;
            }
            for(int i=0;i<=k+1&&i<n;i++){
                double h1=H[i*n+k],h2=H[i*n+(k+1)];
                H[i*n+k]=c*h1-s*h2; H[i*n+(k+1)]=s*h1+c*h2;
            }
        }
    }
    for(int i=0;i<n;i++){
        if(i<n-1&&fabs(H[(i+1)*n+i])>1e-8){
            double a=H[i*n+i],b=H[i*n+(i+1)],c=H[(i+1)*n+i],d=H[(i+1)*n+(i+1)];
            double tr=a+d,det=a*d-b*c,disc=tr*tr-4.0*det;
            if(disc>=0){
                double sd=sqrt(disc);
                eig_real[i]=(tr+sd)*0.5; eig_imag[i]=0;
                eig_real[i+1]=(tr-sd)*0.5; eig_imag[i+1]=0;
            }else{
                eig_real[i]=tr*0.5; eig_imag[i]=sqrt(-disc)*0.5;
                eig_real[i+1]=eig_real[i]; eig_imag[i+1]=-eig_imag[i];
            }
            i++;
        }else{eig_real[i]=H[i*n+i]; eig_imag[i]=0;}
    }
    return 0;
}

int mat_schur_decomp(const double *A, double *T, double *U, int n, int max_iter) {
    if(!A||!T||!U||n<=0) return -1;
    double H[32*32];
    mat_hessenberg(A,H,U,n);
    if(max_iter<=0) max_iter=200;
    for(int iter=0;iter<max_iter;iter++){
        int converged=1;
        for(int i=0;i<n-1;i++){
            if(i<n-2&&fabs(H[(i+1)*n+i])>1e-12&&fabs(H[(i+2)*n+(i+1)])>1e-12){converged=0;i++;}
            else if(fabs(H[(i+1)*n+i])>1e-12) converged=0;
        }
        if(converged) break;
        double a=H[(n-2)*n+(n-2)],b=H[(n-2)*n+(n-1)],c=H[(n-1)*n+(n-2)],d=H[(n-1)*n+(n-1)];
        double tr=a+d,det=a*d-b*c,disc=tr*tr-4.0*det,shift;
        if(disc>=0){double sd=sqrt(disc);double mu1=(tr+sd)*0.5,mu2=(tr-sd)*0.5;shift=(fabs(mu1-d)<fabs(mu2-d))?mu1:mu2;}
        else shift=tr*0.5;
        for(int k=0;k<n-1;k++){
            double x=H[k*n+k]-shift,y=H[(k+1)*n+k],r=sqrt(x*x+y*y);
            if(r<1e-14) continue;
            double cs=x/r,sn=-y/r;
            for(int j=k;j<n;j++){double h1=H[k*n+j],h2=H[(k+1)*n+j];H[k*n+j]=cs*h1-sn*h2;H[(k+1)*n+j]=sn*h1+cs*h2;}
            for(int i=0;i<=k+1&&i<n;i++){double h1=H[i*n+k],h2=H[i*n+(k+1)];H[i*n+k]=cs*h1-sn*h2;H[i*n+(k+1)]=sn*h1+cs*h2;}
            if(U)for(int i=0;i<n;i++){double u1=U[i*n+k],u2=U[i*n+(k+1)];U[i*n+k]=cs*u1-sn*u2;U[i*n+(k+1)]=sn*u1+cs*u2;}
        }
    }
    mat_copy(H,T,n,n);
    return 0;
}

int mat_expm_scaling_squaring(const double *A, double *F, int n, double tol) {
    if(!A||!F||n<=0) return -1;
    if(tol<=0) tol=1e-12;
    double normA=mat_norm_inf(A,n,n);
    int s=(int)ceil(log2(normA+1e-16)); if(s<0) s=0;
    double scale=pow(2.0,-s);
    double As[32*32]; mat_copy(A,As,n,n); mat_scale(As,scale,n,n);
    double c[7]={1.0,0.5,5.0/44.0,1.0/66.0,1.0/792.0,1.0/15840.0,1.0/665280.0};
    double As2[32*32],As3[32*32],As4[32*32],As5[32*32],As6[32*32];
    mat_mul(As,As,As2,n,n,n); mat_mul(As2,As,As3,n,n,n); mat_mul(As3,As,As4,n,n,n);
    mat_mul(As4,As,As5,n,n,n); mat_mul(As5,As,As6,n,n,n);
    double *Ap[7]; Ap[0]=(double*)calloc(n*n,sizeof(double)); mat_eye(Ap[0],n);
    Ap[1]=As; Ap[2]=As2; Ap[3]=As3; Ap[4]=As4; Ap[5]=As5; Ap[6]=As6;
    double Num[32*32],Den[32*32]; mat_eye(Num,n); mat_eye(Den,n);
    double sign=-1.0;
    for(int k=1;k<=6;k++){for(int i=0;i<n*n;i++){Num[i]+=sign*c[k]*Ap[k][i];Den[i]+=c[k]*Ap[k][i];}sign=-sign;}
    double F_scaled[32*32],rhs[32],col[32];
    for(int j=0;j<n;j++){
        for(int i=0;i<n;i++) rhs[i]=Num[i*n+j];
        if(mat_solve_lu(Den,rhs,col,n)!=0){mat_zero(F,n,n);free(Ap[0]);return -1;}
        for(int i=0;i<n;i++) F_scaled[i*n+j]=col[i];
    }
    mat_copy(F_scaled,F,n,n);
    for(int k=0;k<s;k++){double tmp[32*32];mat_mul(F,F,tmp,n,n,n);mat_copy(tmp,F,n,n);}
    free(Ap[0]);
    return 0;
}

int mat_sylvester(const double *A, const double *B, const double *C, double *X, int m, int n) {
    if(!A||!B||!C||!X||m<=0||n<=0) return -1;
    double T[32*32],U[32*32],S[32*32],V[32*32];
    mat_schur_decomp(A,T,U,m,200); mat_schur_decomp(B,S,V,n,200);
    double UT[32*32],C_tmp[32*32],C_tilde[32*32];
    mat_transpose(U,UT,m,m); mat_mul(UT,C,C_tmp,m,m,n); mat_mul(C_tmp,V,C_tilde,m,n,n);
    double Y[32*32]; mat_zero(Y,m,n);
    for(int j=0;j<n;j++) for(int i=m-1;i>=0;i--){
        double s=C_tilde[i*n+j];
        for(int k=i+1;k<m;k++) s-=T[i*m+k]*Y[k*n+j];
        for(int k=0;k<j;k++) s-=Y[i*n+k]*S[k*n+j];
        double denom=T[i*m+i]+S[j*n+j];
        if(fabs(denom)<MAT_EPS) return -1;
        Y[i*n+j]=s/denom;
    }
    double UY[32*32],VT[32*32];
    mat_mul(U,Y,UY,m,m,n); mat_transpose(V,VT,n,n); mat_mul(UY,VT,X,m,n,n);
    return 0;
}

double mat_cond_number(const double *A, int n) {
    if(!A||n<=0) return 0.0;
    double normA=mat_norm_inf(A,n,n);
    if(normA<MAT_EPS) return 0.0;
    double b[32],x[32];
    for(int i=0;i<n;i++) b[i]=(i%2==0)?1.0:-1.0;
    if(mat_solve_lu(A,b,x,n)!=0) return 1e16;
    double norm_inv=0;
    for(int i=0;i<n;i++) if(fabs(x[i])>norm_inv) norm_inv=fabs(x[i]);
    for(int iter=0;iter<5;iter++){
        for(int i=0;i<n;i++) b[i]=(x[i]>=0)?1.0:-1.0;
        double aT[32*32],y[32]; mat_transpose(A,aT,n,n);
        if(mat_solve_lu(aT,b,y,n)!=0) break;
        for(int i=0;i<n;i++) b[i]=(y[i]>=0)?1.0:-1.0;
        if(mat_solve_lu(A,b,x,n)!=0) break;
        double nrm=mat_norm2(x,n);
        if(nrm<=norm_inv) break;
        norm_inv=nrm;
    }
    return normA*norm_inv;
}

int mat_are_schur(const double *A, const double *B, const double *Q, const double *Rinv, double *X, int n, int m) {
    if(!A||!B||!Q||!Rinv||!X||n<=0||m<=0) return -1;
    int n2=2*n;
    double H[64*64]; mat_zero(H,n2,n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) H[i*n2+j]=A[i*n+j];
    double BRinv[32*32],BRinvBT[32*32],BT[32*32];
    mat_mul(B,Rinv,BRinv,n,m,m); mat_transpose(B,BT,m,n); mat_mul(BRinv,BT,BRinvBT,n,m,n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) H[i*n2+(n+j)]=-BRinvBT[i*n+j];
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) H[(n+i)*n2+j]=-Q[i*n+j];
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) H[(n+i)*n2+(n+j)]=-A[j*n+i];
    double T[64*64],U[64*64];
    mat_schur_decomp(H,T,U,n2,500);
    double U11[32*32],U21[32*32]; int stable_count=0;
    for(int j=0;j<n2&&stable_count<n;j++){
        if(T[j*n2+j]<-MAT_EPS){
            for(int i=0;i<n;i++){U11[i*n+stable_count]=U[i*n2+j];U21[i*n+stable_count]=U[(n+i)*n2+j];}
            stable_count++;
        }
    }
    if(stable_count<n) return -1;
    double rhs[32],col[32];
    for(int j=0;j<n;j++){
        for(int i=0;i<n;i++) rhs[i]=U21[i*n+j];
        if(mat_solve_lu(U11,rhs,col,n)!=0) return -1;
        for(int i=0;i<n;i++) X[i*n+j]=col[i];
    }
    return 0;
}
''')

print("matrix_utils.c done")
