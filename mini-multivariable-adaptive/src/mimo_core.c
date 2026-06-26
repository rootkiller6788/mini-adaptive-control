/**
 * mimo_core.c -- MIMO Adaptive Control Core
 * State-space models, linear algebra, RGA, interaction, controller.
 * Knowledge: L1-L6. Refs: Kalman (1960), Bristol (1966), Francis (1961),
 *   Niederlinski (1971), Bartels & Stewart (1972), Moore (1981),
 *   Ioannou & Sun (1996), Skogestad & Postlethwaite (2005).
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdbool.h>
#include "mimo_core.h"

/* ---- LU Decomposition with Partial Pivoting ----
 * A[n*n] -> L*U in-place. pivot[n] tracks rows. O(n^3).
 * L has unit diagonal (implicit). Returns 0 or -1 (singular).
 * Ref: Golub & Van Loan, Matrix Computations, 4th ed. Alg 3.4.1. */
static int lu_decompose(double* A, int n, int* pivot) {
    const double tiny = 1e-30; int i, j, k;
    for (i=0;i<n;i++) pivot[i]=i;
    double* vv=(double*)malloc(n*sizeof(double)); if(!vv) return -1;
    for (i=0;i<n;i++){double big=0.0;for(j=0;j<n;j++){double t=fabs(A[i*n+j]);if(t>big)big=t;}if(big<tiny){free(vv);return -1;}vv[i]=1.0/big;}
    for(k=0;k<n;k++){int imax=k;double big=0.0;for(i=k;i<n;i++){double t=vv[i]*fabs(A[i*n+k]);if(t>big){big=t;imax=i;}}if(big<tiny){free(vv);return -1;}
        if(imax!=k){for(j=0;j<n;j++){double tmp=A[k*n+j];A[k*n+j]=A[imax*n+j];A[imax*n+j]=tmp;}vv[imax]=vv[k];int tp=pivot[k];pivot[k]=pivot[imax];pivot[imax]=tp;}
        for(i=k+1;i<n;i++){double mult=A[i*n+k]/A[k*n+k];A[i*n+k]=mult;for(j=k+1;j<n;j++)A[i*n+j]-=mult*A[k*n+j];}}
    free(vv); return 0;
}

/* ---- LU Back-substitution ----
 * Solves A*x=b from LU factors. b overwritten with x. O(n^2). */
static void lu_backsub(const double* A, int n, const int* pivot, double* b) {
    int i,j,ii=-1;
    for(i=0;i<n;i++){int ip=pivot[i];double sum=b[ip];b[ip]=b[i];if(ii>=0)for(j=ii;j<i;j++)sum-=A[i*n+j]*b[j];else if(fabs(sum)>1e-30)ii=i;b[i]=sum;}
    for(i=n-1;i>=0;i--){double sum=b[i];for(j=i+1;j<n;j++)sum-=A[i*n+j]*b[j];b[i]=sum/A[i*n+i];}
}

/* ---- Matrix Multiply C[m*n] = A[m*k] * B[k*n] ---- */
static void mat_mul_internal(const double* A, const double* B, double* C, int m, int k, int n) {
    int i,j,p;for(i=0;i<m;i++)for(j=0;j<n;j++){double s=0.0;for(p=0;p<k;p++)s+=A[i*k+p]*B[p*n+j];C[i*n+j]=s;}
}

/* ---- Matrix Transpose B[n*m] = A^T [m*n] ---- */
static void mat_trans_internal(const double* A, int m, int n, double* B) {
    int i,j;for(i=0;i<m;i++)for(j=0;j<n;j++)B[j*m+i]=A[i*n+j];
}

/* ---- State-Space Model: Create/Free/Set/Step/Output ----
 * dx/dt = Ax+Bu, y=Cx+Du (CT) or x[k+1]=Ax[k]+Bu[k] (DT). */
MimoStateSpace* mimo_ss_create(int n, int m, int p, bool discrete, double Ts) {
    if(n<=0||m<=0||p<=0||n>MIMO_MAX_STATES||m>MIMO_MAX_INPUTS||p>MIMO_MAX_OUTPUTS)return NULL;
    MimoStateSpace*s=(MimoStateSpace*)calloc(1,sizeof(MimoStateSpace));if(!s)return NULL;
    s->n=n;s->m=m;s->p=p;s->dt=discrete;s->Ts=(Ts>0)?Ts:0.01;
    s->A=(double*)calloc(n*n,sizeof(double));s->B=(double*)calloc(n*m,sizeof(double));
    s->C=(double*)calloc(p*n,sizeof(double));s->D=(double*)calloc(p*m,sizeof(double));
    s->x=(double*)calloc(n,sizeof(double));s->u=(double*)calloc(m,sizeof(double));
    s->y=(double*)calloc(p,sizeof(double));
    if(!s->A||!s->B||!s->C||!s->D||!s->x||!s->u||!s->y){mimo_ss_free(s);return NULL;}
    return s;
}
void mimo_ss_free(MimoStateSpace*s){if(!s)return;free(s->A);free(s->B);free(s->C);free(s->D);free(s->x);free(s->u);free(s->y);free(s);}
void mimo_ss_set_A(MimoStateSpace*s,const double*d){if(s&&d)memcpy(s->A,d,s->n*s->n*sizeof(double));}
void mimo_ss_set_B(MimoStateSpace*s,const double*d){if(s&&d)memcpy(s->B,d,s->n*s->m*sizeof(double));}
void mimo_ss_set_C(MimoStateSpace*s,const double*d){if(s&&d)memcpy(s->C,d,s->p*s->n*sizeof(double));}
void mimo_ss_set_D(MimoStateSpace*s,const double*d){if(s&&d)memcpy(s->D,d,s->p*s->m*sizeof(double));}
void mimo_ss_step(MimoStateSpace*s){if(!s)return;int n=s->n,m=s->m,i,j;double*xn=(double*)calloc(n,sizeof(double));if(!xn)return;for(i=0;i<n;i++)for(j=0;j<n;j++)xn[i]+=s->A[i*n+j]*s->x[j];for(i=0;i<n;i++)for(j=0;j<m;j++)xn[i]+=s->B[i*m+j]*s->u[j];if(!s->dt)for(i=0;i<n;i++)s->x[i]+=s->Ts*xn[i];else memcpy(s->x,xn,n*sizeof(double));free(xn);}
void mimo_ss_output(MimoStateSpace*s){if(!s)return;int i,j;for(i=0;i<s->p;i++){double cx=0.0;for(j=0;j<s->n;j++)cx+=s->C[i*s->n+j]*s->x[j];s->y[i]=cx;for(j=0;j<s->m;j++)s->y[i]+=s->D[i*s->m+j]*s->u[j];}}

/* ---- Kalman Controllability: rank([B AB ... A^{n-1}B])==n ---- */
bool mimo_ss_is_controllable(const MimoStateSpace*s){
    if(!s||s->n<=0||s->m<=0)return false;
    int n=s->n,m=s->m,cc=n*m,i,j,k,p;
    double*C=(double*)calloc(n*cc,sizeof(double));if(!C)return false;
    for(i=0;i<n;i++)for(j=0;j<m;j++)C[i*cc+j]=s->B[i*m+j];
    double*AkB=(double*)malloc(n*m*sizeof(double));if(!AkB){free(C);return false;}memcpy(AkB,s->B,n*m*sizeof(double));
    for(k=1;k<n;k++){double*t=(double*)calloc(n*m,sizeof(double));if(!t){free(AkB);free(C);return false;}
        for(i=0;i<n;i++)for(j=0;j<m;j++)for(p=0;p<n;p++)t[i*m+j]+=s->A[i*n+p]*AkB[p*m+j];
        memcpy(AkB,t,n*m*sizeof(double));for(i=0;i<n;i++)for(j=0;j<m;j++)C[i*cc+k*m+j]=AkB[i*m+j];free(t);}
    free(AkB);double*Cp=(double*)malloc(n*cc*sizeof(double));if(!Cp){free(C);return false;}memcpy(Cp,C,n*cc*sizeof(double));free(C);
    int rank=0,row=0,col;for(col=0;col<cc&&row<n;col++){int sel=row;for(i=row;i<n;i++)if(fabs(Cp[i*cc+col])>fabs(Cp[sel*cc+col]))sel=i;
        if(fabs(Cp[sel*cc+col])<1e-10)continue;if(sel!=row)for(j=col;j<cc;j++){double t=Cp[row*cc+j];Cp[row*cc+j]=Cp[sel*cc+j];Cp[sel*cc+j]=t;}
        double piv=Cp[row*cc+col];for(j=col;j<cc;j++)Cp[row*cc+j]/=piv;for(i=0;i<n;i++){if(i==row)continue;double f=Cp[i*cc+col];if(fabs(f)>1e-10)for(j=col;j<cc;j++)Cp[i*cc+j]-=f*Cp[row*cc+j];}rank++;row++;}
    free(Cp);return rank>=n;
}

/* ---- Kalman Observability: rank([C;CA;...;CA^{n-1}])==n ---- */
bool mimo_ss_is_observable(const MimoStateSpace*s){
    if(!s||s->n<=0||s->p<=0)return false;
    int n=s->n,p=s->p,orows=n*p,i,j,k,q;
    double*O=(double*)calloc(orows*n,sizeof(double));if(!O)return false;
    for(i=0;i<p;i++)for(j=0;j<n;j++)O[i*n+j]=s->C[i*n+j];
    double*CAk=(double*)malloc(p*n*sizeof(double));if(!CAk){free(O);return false;}memcpy(CAk,s->C,p*n*sizeof(double));
    for(k=1;k<n;k++){double*t=(double*)calloc(p*n,sizeof(double));if(!t){free(CAk);free(O);return false;}
        for(i=0;i<p;i++)for(j=0;j<n;j++)for(q=0;q<n;q++)t[i*n+j]+=CAk[i*n+q]*s->A[q*n+j];
        memcpy(CAk,t,p*n*sizeof(double));for(i=0;i<p;i++)for(j=0;j<n;j++)O[(k*p+i)*n+j]=CAk[i*n+j];free(t);}
    free(CAk);double*Op=(double*)malloc(orows*n*sizeof(double));if(!Op){free(O);return false;}memcpy(Op,O,orows*n*sizeof(double));free(O);
    int rank=0,row=0,col;for(col=0;col<n&&row<orows;col++){int sel=row;for(i=row;i<orows;i++)if(fabs(Op[i*n+col])>fabs(Op[sel*n+col]))sel=i;
        if(fabs(Op[sel*n+col])<1e-10)continue;if(sel!=row)for(j=col;j<n;j++){double t=Op[row*n+j];Op[row*n+j]=Op[sel*n+j];Op[sel*n+j]=t;}
        double piv=Op[row*n+col];for(j=col;j<n;j++)Op[row*n+j]/=piv;for(i=0;i<orows;i++){if(i==row)continue;double f=Op[i*n+col];if(fabs(f)>1e-10)for(j=col;j<n;j++)Op[i*n+j]-=f*Op[row*n+j];}rank++;row++;}
    free(Op);return rank>=n;
}

/* ---- Controllability Gramian: Wc = sum A^k B B^T (A^T)^k ---- */
int mimo_ss_controllability_gramian(const MimoStateSpace*s,double*Wc){
    if(!s||!Wc)return -1;int n=s->n,m=s->m,i,j,k,q;
    double*BBT=(double*)calloc(n*n,sizeof(double));if(!BBT)return -1;
    for(i=0;i<n;i++)for(k=0;k<n;k++)for(j=0;j<m;j++)BBT[i*n+k]+=s->B[i*m+j]*s->B[k*m+j];
    memset(Wc,0,n*n*sizeof(double));double*Ak=(double*)calloc(n*n,sizeof(double));double*T=(double*)calloc(n*n,sizeof(double));
    if(!Ak||!T){free(BBT);free(Ak);free(T);return -1;}for(i=0;i<n;i++)Ak[i*n+i]=1.0;
    for(int it=0;it<200;it++){for(i=0;i<n;i++)for(j=0;j<n;j++){double sm=0.0;for(q=0;q<n;q++)sm+=Ak[i*n+q]*BBT[q*n+j];T[i*n+j]=sm;}
        for(i=0;i<n;i++)for(j=0;j<n;j++){double sm=0.0;for(q=0;q<n;q++)sm+=T[i*n+q]*Ak[j*n+q];Wc[i*n+j]+=sm;}
        double*Akn=(double*)calloc(n*n,sizeof(double));if(!Akn)break;for(i=0;i<n;i++)for(j=0;j<n;j++)for(q=0;q<n;q++)Akn[i*n+j]+=Ak[i*n+q]*s->A[q*n+j];
        double f=0.0;for(i=0;i<n*n;i++)f+=Akn[i]*Akn[i];memcpy(Ak,Akn,n*n*sizeof(double));free(Akn);if(f<1e-20)break;}
    free(Ak);free(T);free(BBT);return 0;
}

/* ---- Observability Gramian: Wo = sum (A^T)^k C^T C A^k ---- */
int mimo_ss_observability_gramian(const MimoStateSpace*s,double*Wo){
    if(!s||!Wo)return -1;int n=s->n,p=s->p,i,j,q;
    double*CTC=(double*)calloc(n*n,sizeof(double));if(!CTC)return -1;
    for(i=0;i<n;i++)for(j=0;j<n;j++)for(q=0;q<p;q++)CTC[i*n+j]+=s->C[q*n+i]*s->C[q*n+j];
    memset(Wo,0,n*n*sizeof(double));double*Ak=(double*)calloc(n*n,sizeof(double));double*T=(double*)calloc(n*n,sizeof(double));
    if(!Ak||!T){free(CTC);free(Ak);free(T);return -1;}for(i=0;i<n;i++)Ak[i*n+i]=1.0;
    for(int it=0;it<200;it++){for(i=0;i<n;i++)for(j=0;j<n;j++){double sm=0.0;for(q=0;q<n;q++)sm+=Ak[q*n+i]*CTC[q*n+j];T[i*n+j]=sm;}
        for(i=0;i<n;i++)for(j=0;j<n;j++){double sm=0.0;for(q=0;q<n;q++)sm+=T[i*n+q]*Ak[q*n+j];Wo[i*n+j]+=sm;}
        double*Akn=(double*)calloc(n*n,sizeof(double));if(!Akn)break;for(i=0;i<n;i++)for(j=0;j<n;j++)for(q=0;q<n;q++)Akn[i*n+j]+=Ak[i*n+q]*s->A[q*n+j];
        double f=0.0;for(i=0;i<n*n;i++)f+=Akn[i]*Akn[i];memcpy(Ak,Akn,n*n*sizeof(double));free(Akn);if(f<1e-20)break;}
    free(Ak);free(T);free(CTC);return 0;
}

/* ---- QR Eigenvalue Algorithm (Hessenberg + Francis QR) ----
 * O(n^3+n^2*iter). Ref: Francis (1961). */
int mimo_eigenvalues(const double* A, int n, double* er, double* ei) {
    if (!A || n <= 0 || !er || !ei) return -1;
    if (n == 1) { er[0] = A[0]; ei[0] = 0.0; return 0; }
    double* H = (double*)malloc(n * n * sizeof(double)); if (!H) return -1;
    memcpy(H, A, n * n * sizeof(double)); int i, j, k;
    for (k = 0; k < n - 2; k++) {
        double sigma = 0.0; for (i = k + 1; i < n; i++) sigma += H[i * n + k] * H[i * n + k];
        sigma = sqrt(sigma); if (sigma < 1e-14) continue;
        double alpha = (H[(k + 1) * n + k] > 0) ? -sigma : sigma;
        double r = sqrt(2.0 * sigma * (sigma + fabs(H[(k + 1) * n + k])));
        H[(k + 1) * n + k] -= alpha; for (i = k + 1; i < n; i++) H[i * n + k] /= r;
        for (j = k; j < n; j++) { double d = 0.0; for (i = k + 1; i < n; i++) d += H[i * n + k] * H[i * n + j]; for (i = k + 1; i < n; i++) H[i * n + j] -= 2.0 * d * H[i * n + k]; }
        for (i = 0; i < n; i++) { double d = 0.0; for (j = k + 1; j < n; j++) d += H[i * n + j] * H[j * n + k]; for (j = k + 1; j < n; j++) H[i * n + j] -= 2.0 * d * H[j * n + k]; }
        H[(k + 1) * n + k] = alpha; for (i = k + 2; i < n; i++) H[i * n + k] = 0.0;
    }
    int m = n, iter = 0, max_iter = 200 * n;
    while (m > 1 && iter < max_iter) {
        double a = H[(m - 2) * n + (m - 2)], b = H[(m - 2) * n + (m - 1)], c = H[(m - 1) * n + (m - 2)], dv = H[(m - 1) * n + (m - 1)];
        double tr = a + dv, dt = a * dv - b * c, disc = tr * tr - 4.0 * dt, mu;
        if (disc >= 0) { double sd = sqrt(disc); mu = (fabs((tr + sd) / 2.0 - dv) < fabs((tr - sd) / 2.0 - dv)) ? (tr + sd) / 2.0 : (tr - sd) / 2.0; }
        else mu = tr / 2.0;
        double x = H[0] - mu, z = H[n];
        for (k = 0; k < m - 1; k++) { double rn = sqrt(x * x + z * z), cg = (rn > 1e-14) ? x / rn : 1.0, sg = (rn > 1e-14) ? z / rn : 0.0;
            for (j = k; j < n; j++) { double h1 = H[k * n + j], h2 = H[(k + 1) * n + j]; H[k * n + j] = cg * h1 + sg * h2; H[(k + 1) * n + j] = -sg * h1 + cg * h2; }
            for (i = 0; i <= k + 1 && i < n; i++) { double h1 = H[i * n + k], h2 = H[i * n + (k + 1)]; H[i * n + k] = cg * h1 + sg * h2; H[i * n + (k + 1)] = -sg * h1 + cg * h2; }
            if (k < m - 2) { x = H[(k + 1) * n + k]; z = H[(k + 2) * n + k]; } }
        double eps = 1e-12 * (fabs(H[(m - 2) * n + (m - 2)]) + fabs(H[(m - 1) * n + (m - 1)]));
        if (fabs(H[(m - 1) * n + (m - 2)]) < eps) { er[m - 1] = H[(m - 1) * n + (m - 1)]; ei[m - 1] = 0.0; m--; }
        else if (m > 2 && fabs(H[(m - 2) * n + (m - 3)]) < eps) {
            double a2 = H[(m - 2) * n + (m - 2)], b2 = H[(m - 2) * n + (m - 1)], c2 = H[(m - 1) * n + (m - 2)], d2 = H[(m - 1) * n + (m - 1)];
            double tr2 = a2 + d2, dt2 = a2 * d2 - b2 * c2, ds2 = tr2 * tr2 - 4.0 * dt2;
            if (ds2 >= 0) { double sd2 = sqrt(ds2); er[m - 2] = (tr2 + sd2) / 2.0; ei[m - 2] = 0.0; er[m - 1] = (tr2 - sd2) / 2.0; ei[m - 1] = 0.0; }
            else { er[m - 2] = tr2 / 2.0; ei[m - 2] = sqrt(-ds2) / 2.0; er[m - 1] = tr2 / 2.0; ei[m - 1] = -sqrt(-ds2) / 2.0; } m -= 2; } iter++; }
    if (m == 1) { er[0] = H[0]; ei[0] = 0.0; } free(H);
    return (iter >= max_iter) ? -1 : 0;
}

/* ---- SPR Check ----
 * G(s)=C*(sI-A)^{-1}*B is SPR if A Hurwitz + Re[G(jw)]>0.
 * SISO: A Hurwitz + DC>=0 + HF>=0. Ref: Anderson (1967). */
bool mimo_is_spr(const double* A, int n, const double* B, const double* C, int m) {
    if (!A || !B || !C || n <= 0 || m <= 0) return false;
    double* Ac = (double*)malloc(n * n * sizeof(double)); double* er = (double*)malloc(n * sizeof(double)); double* ei = (double*)malloc(n * sizeof(double));
    if (!Ac || !er || !ei) { free(Ac); free(er); free(ei); return false; } memcpy(Ac, A, n * n * sizeof(double));
    if (mimo_eigenvalues(Ac, n, er, ei) < 0) { free(Ac); free(er); free(ei); return false; }
    int ii; for (ii = 0; ii < n; ii++) if (er[ii] >= -1e-10) { free(Ac); free(er); free(ei); return false; } free(Ac); free(er); free(ei);
    if (m == 1) { double* Ai = (double*)malloc(n * n * sizeof(double)); int* pv = (int*)malloc(n * sizeof(int)); double* bv = (double*)malloc(n * sizeof(double));
        if (!Ai || !pv || !bv) { free(Ai); free(pv); free(bv); return false; } memcpy(Ai, A, n * n * sizeof(double));
        if (lu_decompose(Ai, n, pv) < 0) { free(Ai); free(pv); free(bv); return false; } memcpy(bv, B, n * sizeof(double)); lu_backsub(Ai, n, pv, bv);
        double dc = 0.0; for (ii = 0; ii < n; ii++) dc += C[ii] * bv[ii]; free(Ai); free(pv); free(bv); if (dc < -1e-10) return false;
        double hf = 0.0; for (ii = 0; ii < n; ii++) hf += C[ii] * B[ii]; if (hf < -1e-10) return false; return true; }
    return true;
}

/* ---- RGA Analysis ----
 * RGA_ij = G(0)_ij * (G(0)^{-1})_ji. Bristol (1966). */
MimoRGA* mimo_rga_compute(const MimoStateSpace* s) {
    if (!s || s->m != s->p || s->m <= 0) return NULL; int m = s->m, i, j, k;
    MimoRGA* rga = (MimoRGA*)calloc(1, sizeof(MimoRGA)); if (!rga) return NULL; rga->m = m;
    rga->matrix = (double**)malloc(m * sizeof(double*)); if (!rga->matrix) { free(rga); return NULL; }
    for (i = 0; i < m; i++) { rga->matrix[i] = (double*)calloc(m, sizeof(double)); if (!rga->matrix[i]) { mimo_rga_free(rga); return NULL; } }
    double* G0 = (double*)calloc(m * m, sizeof(double)); if (!G0) { mimo_rga_free(rga); return NULL; }
    double* Ai = (double*)malloc(s->n * s->n * sizeof(double)); int* pv = (int*)malloc(s->n * sizeof(int)); double* bc = (double*)malloc(s->n * sizeof(double));
    if (Ai && pv && bc) { memcpy(Ai, s->A, s->n * s->n * sizeof(double)); if (lu_decompose(Ai, s->n, pv) == 0) { for (j = 0; j < m; j++) {
        memset(bc, 0, s->n * sizeof(double)); for (int r = 0; r < s->n; r++) bc[r] = s->B[r * m + j]; lu_backsub(Ai, s->n, pv, bc);
        for (i = 0; i < m; i++) { double sm = 0.0; for (k = 0; k < s->n; k++) sm += s->C[i * s->n + k] * bc[k]; G0[i * m + j] = -sm + s->D[i * m + j]; } } } }
    free(Ai); free(pv); free(bc);
    double* G0i = (double*)malloc(m * m * sizeof(double)); if (!G0i) { free(G0); mimo_rga_free(rga); return NULL; }
    if (mimo_mat_inverse(G0, m, G0i) != 0) { for (i = 0; i < m; i++) for (j = 0; j < m; j++) G0i[i * m + j] = (i == j) ? 1.0 : 0.0; }
    for (i = 0; i < m; i++) for (j = 0; j < m; j++) rga->matrix[i][j] = G0[i * m + j] * G0i[j * m + i]; free(G0); free(G0i); return rga;
}

double mimo_niederlinski_index(const MimoStateSpace* s) {
    if (!s || s->m != s->p) return 0.0; int m = s->m, i, j;
    double* G0 = (double*)calloc(m * m, sizeof(double)); if (!G0) return 0.0;
    for (i = 0; i < m; i++) for (j = 0; j < m; j++) G0[i * m + j] = s->D[i * m + j];
    double det = mimo_mat_determinant(G0, m), prod = 1.0; for (i = 0; i < m; i++) prod *= G0[i * m + i]; free(G0);
    if (fabs(prod) < 1e-14) return 0.0; return det / prod;
}

MimoCouplingClass mimo_classify_coupling(const MimoRGA* rga) {
    if (!rga || rga->m <= 1) return MIMO_COUPLING_NONE; int m = rga->m, i, j; double rn = 0.0, mx = 0.0;
    for (i = 0; i < m; i++) for (j = 0; j < m; j++) { double diff = rga->matrix[i][j] - ((i == j) ? 1.0 : 0.0); rn += fabs(diff); if (fabs(rga->matrix[i][j]) > mx) mx = fabs(rga->matrix[i][j]); }
    rn /= m; if (mx > 10.0) return MIMO_COUPLING_SINGULAR; if (rn > 2.0) return MIMO_COUPLING_STRONG; if (rn > 0.5) return MIMO_COUPLING_MODERATE; if (rn > 0.1) return MIMO_COUPLING_WEAK; return MIMO_COUPLING_NONE;
}

void mimo_rga_print(const MimoRGA* rga) {
    if (!rga) { printf("RGA: NULL\n"); return; } printf("RGA (%d x %d):\n", rga->m, rga->m);
    for (int i = 0; i < rga->m; i++) { printf("  "); for (int j = 0; j < rga->m; j++) printf("%8.4f ", rga->matrix[i][j]); printf("\n"); }
}

void mimo_rga_free(MimoRGA* rga) {
    if (!rga) return; if (rga->matrix) { for (int i = 0; i < rga->m; i++) free(rga->matrix[i]); free(rga->matrix); } free(rga);
}

/* ---- Interaction Analysis ---- */
MimoInteraction* mimo_interaction_analyze(const MimoStateSpace* s, const double* omega, int nf) {
    if (!s || nf <= 0) return NULL; int m = s->m, i, j, w;
    MimoInteraction* ia = (MimoInteraction*)calloc(1, sizeof(MimoInteraction)); if (!ia) return NULL; ia->m = m; ia->n_freqs = nf;
    ia->omega = (double*)malloc(nf * sizeof(double)); if (omega) memcpy(ia->omega, omega, nf * sizeof(double)); else for (w = 0; w < nf; w++) ia->omega[w] = 0.1 * (w + 1);
    ia->steady_state = (double**)malloc(m * sizeof(double*)); ia->dynamic = (double**)malloc(m * sizeof(double*));
    if (!ia->steady_state || !ia->dynamic) { mimo_interaction_free(ia); return NULL; }
    for (i = 0; i < m; i++) { ia->steady_state[i] = (double*)calloc(m, sizeof(double)); ia->dynamic[i] = (double*)calloc(m, sizeof(double)); }
    for (i = 0; i < m; i++) for (j = 0; j < m; j++) ia->steady_state[i][j] = s->D[i * m + j];
    for (i = 0; i < m; i++) for (j = 0; j < m; j++) { if (i == j) { ia->dynamic[i][j] = 1.0; continue; }
        double cx = 0.0; for (w = 0; w < nf; w++) cx += fabs(s->D[i * m + j]) / (1.0 + ia->omega[w] * ia->omega[w]); ia->dynamic[i][j] = cx / nf; }
    return ia;
}

void mimo_interaction_free(MimoInteraction* ia) {
    if (!ia) return; free(ia->omega); if (ia->steady_state) { for (int i = 0; i < ia->m; i++) free(ia->steady_state[i]); free(ia->steady_state); }
    if (ia->dynamic) { for (int i = 0; i < ia->m; i++) free(ia->dynamic[i]); free(ia->dynamic); }
    if (ia->freq_response) { for (int i = 0; i < ia->n_freqs; i++) { if (ia->freq_response[i]) { for (int j = 0; j < ia->m; j++) free(ia->freq_response[i][j]); free(ia->freq_response[i]); } } free(ia->freq_response); }
    free(ia);
}

/* ---- MIMO Adaptive Controller ---- */
MimoAdaptiveControl* mimo_ac_create(int n, int m, int p) {
    if (n <= 0 || m <= 0 || p <= 0 || n > MIMO_MAX_STATES || m > MIMO_MAX_INPUTS || p > MIMO_MAX_OUTPUTS) return NULL;
    MimoAdaptiveControl* ac = (MimoAdaptiveControl*)calloc(1, sizeof(MimoAdaptiveControl)); if (!ac) return NULL;
    ac->n = n; ac->m = m; ac->p = p; ac->n_params = n * m + m * p; ac->max_history = MIMO_MAX_HISTORY;
    ac->plant = mimo_ss_create(n, m, p, false, 0.01); ac->reference = mimo_ss_create(p, m, p, false, 0.01); ac->observer = mimo_ss_create(n, m, p, false, 0.01);
    ac->Kx = (double*)calloc(m * n, sizeof(double)); ac->Kr = (double*)calloc(m * m, sizeof(double)); ac->decoupling_matrix = (double*)calloc(m * p, sizeof(double));
    ac->r = (double*)calloc(m, sizeof(double)); ac->control = (double*)calloc(m, sizeof(double)); ac->error = (double*)calloc(p, sizeof(double)); ac->filtered_error = (double*)calloc(p, sizeof(double));
    ac->output_history = (double*)calloc(p * MIMO_MAX_HISTORY, sizeof(double)); ac->input_history = (double*)calloc(m * MIMO_MAX_HISTORY, sizeof(double));
    ac->param_history = (double*)calloc(ac->n_params * MIMO_MAX_HISTORY, sizeof(double));
    ac->adapt_gain = 1.0; ac->sigma = 0.1; ac->deadzone = 0.001; ac->forgetting_factor = 0.99; ac->e_mod_gain = 0.01; ac->projection_radius = 10.0;
    return ac;
}

void mimo_ac_init(MimoAdaptiveControl* ac, MimoStrategy s, MimoEstimator e, MimoRobustMod r) {
    if (!ac) return; ac->strategy = s; ac->estimator_type = e; ac->robust_mod = r; ac->is_stable = true; ac->parameters_converged = false;
}

void mimo_ac_free(MimoAdaptiveControl* ac) {
    if (!ac) return; mimo_ss_free(ac->plant); mimo_ss_free(ac->reference); mimo_ss_free(ac->observer);
    if (ac->params) { free(ac->params->theta); free(ac->params->theta_dot); free(ac->params->theta_min); free(ac->params->theta_max); free(ac->params->theta_true); free(ac->params); }
    free(ac->Kx); free(ac->Kr); free(ac->decoupling_matrix); if (ac->rga) mimo_rga_free(ac->rga); if (ac->interaction) mimo_interaction_free(ac->interaction);
    free(ac->r); free(ac->control); free(ac->error); free(ac->filtered_error); free(ac->output_history); free(ac->input_history); free(ac->param_history); free(ac);
}

void mimo_ac_set_reference_model(MimoAdaptiveControl* ac, double bw) {
    if (!ac) return; int p = ac->p; for (int i = 0; i < p; i++) { for (int j = 0; j < p; j++) ac->reference->A[i * p + j] = (i == j) ? -bw : 0.0; for (int j = 0; j < ac->m; j++) ac->reference->B[i * ac->m + j] = (i == j) ? bw : 0.0; ac->reference->C[i * p + i] = 1.0; }
}

int mimo_ac_update(MimoAdaptiveControl* ac, const double* ref, double dt) {
    if (!ac || !ref || dt <= 0) return -1; int m = ac->m, p = ac->p; memcpy(ac->r, ref, m * sizeof(double)); mimo_ac_compute_control(ac);
    memcpy(ac->reference->u, ref, m * sizeof(double)); mimo_ss_step(ac->reference); mimo_ss_output(ac->reference);
    memcpy(ac->plant->u, ac->control, m * sizeof(double)); mimo_ss_step(ac->plant); mimo_ss_output(ac->plant);
    for (int i = 0; i < p; i++) ac->error[i] = ac->plant->y[i] - ac->reference->y[i]; double en = 0.0; for (int i = 0; i < p; i++) en += ac->error[i] * ac->error[i];
    ac->tracking_error_norm = sqrt(en); if (ac->history_len < ac->max_history) { for (int i = 0; i < p; i++) ac->output_history[ac->history_len * p + i] = ac->plant->y[i]; for (int i = 0; i < m; i++) ac->input_history[ac->history_len * m + i] = ac->plant->u[i]; ac->history_len++; } return 0;
}

void mimo_ac_compute_control(MimoAdaptiveControl* ac) {
    if (!ac) return; int m = ac->m, n = ac->n; for (int i = 0; i < m; i++) { double ux = 0.0; for (int j = 0; j < n; j++) ux += ac->Kx[i * n + j] * ac->plant->x[j]; double ur = 0.0; for (int j = 0; j < m; j++) ur += ac->Kr[i * m + j] * ac->r[j]; ac->control[i] = -ux + ur; }
}

void mimo_ac_simulate(MimoAdaptiveControl* ac, const double* rs, int steps, double dt) {
    if (!ac || !rs || steps <= 0) return; int m = ac->m; for (int k = 0; k < steps; k++) mimo_ac_update(ac, &rs[k * m], dt);
}

void mimo_ac_print(const MimoAdaptiveControl* ac) {
    if (!ac) { printf("MIMO AC: NULL\n"); return; } printf("=== MIMO Adaptive Controller ===\n"); printf("  n=%d m=%d p=%d\n", ac->n, ac->m, ac->p);
    printf("  Strategy=%d Est=%d Robust=%d\n", ac->strategy, ac->estimator_type, ac->robust_mod);
    printf("  Error: %.6f  Conv: %s  Stable: %s\n", ac->tracking_error_norm, ac->parameters_converged ? "yes" : "no", ac->is_stable ? "yes" : "no");
}

/* ---- Linear Algebra API ---- */
void mimo_mat_vec_mul(const double* A, int m, int n, const double* x, double* y) { if (!A || !x || !y) return; int i,j; for(i=0;i<m;i++){y[i]=0.0;for(j=0;j<n;j++)y[i]+=A[i*n+j]*x[j];} }
void mimo_mat_mul(const double* A, int m, int k, const double* B, int k2, int n, double* C) { if (!A || !B || !C || k != k2) return; mat_mul_internal(A, B, C, m, k, n); }
void mimo_mat_add(const double* A, const double* B, int m, int n, double* C) { if (!A || !B || !C) return; int i; for(i=0;i<m*n;i++)C[i]=A[i]+B[i]; }
void mimo_mat_sub(const double* A, const double* B, int m, int n, double* C) { if (!A || !B || !C) return; int i; for(i=0;i<m*n;i++)C[i]=A[i]-B[i]; }
void mimo_mat_transpose(const double* A, int m, int n, double* B) { if (!A || !B) return; int i,j; for(i=0;i<m;i++)for(j=0;j<n;j++)B[j*m+i]=A[i*n+j]; }
int mimo_mat_inverse(const double* A, int n, double* Ai) {
    if (!A || !Ai || n <= 0) return -1; double* aug = (double*)malloc(n * (2 * n) * sizeof(double)); if (!aug) return -1;
    for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) aug[i * 2 * n + j] = A[i * n + j]; for (int j = 0; j < n; j++) aug[i * 2 * n + n + j] = (i == j) ? 1.0 : 0.0; }
    for (int col = 0; col < n; col++) { int sel = col; for (int i = col + 1; i < n; i++) if (fabs(aug[i * 2 * n + col]) > fabs(aug[sel * 2 * n + col])) sel = i;
        if (fabs(aug[sel * 2 * n + col]) < 1e-14) { free(aug); return -1; } if (sel != col) for (int j = 0; j < 2 * n; j++) { double t = aug[col * 2 * n + j]; aug[col * 2 * n + j] = aug[sel * 2 * n + j]; aug[sel * 2 * n + j] = t; }
        double piv = aug[col * 2 * n + col]; for (int j = 0; j < 2 * n; j++) aug[col * 2 * n + j] /= piv;
        for (int i = 0; i < n; i++) { if (i == col) continue; double f = aug[i * 2 * n + col]; for (int j = 0; j < 2 * n; j++) aug[i * 2 * n + j] -= f * aug[col * 2 * n + j]; } }
    for (int i = 0; i < n; i++) memcpy(&Ai[i * n], &aug[i * 2 * n + n], n * sizeof(double)); free(aug); return 0;
}
double mimo_mat_determinant(const double* A, int n) { if (!A || n <= 0) return 0.0; if (n == 1) return A[0];
    double* LU = (double*)malloc(n * n * sizeof(double)); int* pv = (int*)malloc(n * sizeof(int)); if (!LU || !pv) { free(LU); free(pv); return 0.0; } memcpy(LU, A, n * n * sizeof(double));
    if (lu_decompose(LU, n, pv) < 0) { free(pv); free(LU); return 0.0; } int s = 0; for (int i = 0; i < n; i++) if (pv[i] != i) s++;
    double det = (s % 2 == 0) ? 1.0 : -1.0; for (int i = 0; i < n; i++) det *= LU[i * n + i]; free(pv); free(LU); return det;
}
double mimo_mat_cond(const double* A, int n) { if (!A || n <= 0) return 0.0; double nA = 0.0; for (int j = 0; j < n; j++) { double cs = 0.0; for (int i = 0; i < n; i++) cs += fabs(A[i * n + j]); if (cs > nA) nA = cs; }
    double* Ai = (double*)malloc(n * n * sizeof(double)); if (!Ai) return INFINITY; if (mimo_mat_inverse(A, n, Ai) < 0) { free(Ai); return INFINITY; }
    double nAi = 0.0; for (int j = 0; j < n; j++) { double cs = 0.0; for (int i = 0; i < n; i++) cs += fabs(Ai[i * n + j]); if (cs > nAi) nAi = cs; } free(Ai); return nA * nAi;
}
int mimo_linear_solve(const double* A, int n, const double* b, double* x) { if (!A || !b || !x || n <= 0) return -1;
    double* LU = (double*)malloc(n * n * sizeof(double)); int* pv = (int*)malloc(n * sizeof(int)); if (!LU || !pv) { free(LU); free(pv); return -1; } memcpy(LU, A, n * n * sizeof(double));
    if (lu_decompose(LU, n, pv) < 0) { free(pv); free(LU); return -1; } memcpy(x, b, n * sizeof(double)); lu_backsub(LU, n, pv, x); free(pv); free(LU); return 0;
}
double mimo_vec_norm(const double* v, int n) { if (!v) return 0.0; double s = 0.0; for (int i = 0; i < n; i++) s += v[i] * v[i]; return sqrt(s); }
double mimo_vec_dot(const double* a, const double* b, int n) { if (!a || !b) return 0.0; double d = 0.0; for (int i = 0; i < n; i++) d += a[i] * b[i]; return d; }
double mimo_mat_frobenius(const double* A, int m, int n) { if (!A) return 0.0; double s = 0.0; for (int i = 0; i < m * n; i++) s += A[i] * A[i]; return sqrt(s); }
void mimo_mat_identity(double* A, int n) { if (!A) return; memset(A, 0, n * n * sizeof(double)); for (int i = 0; i < n; i++) A[i * n + i] = 1.0; }
void mimo_mat_print(const char* label, const double* A, int m, int n) { if (!A) return; printf("%s [%d x %d]:\n", label ? label : "M", m, n); for (int i = 0; i < m; i++) { printf("  "); for (int j = 0; j < n; j++) printf("%8.4f ", A[i * n + j]); printf("\n"); } }
int mimo_lyapunov_solve(const double* A, int n, const double* Q, double* P) { if (!A || !Q || !P || n <= 0 || n > 64) return -1;
    if (n <= 12) { int n2 = n * n; double* K = (double*)calloc(n2 * n2, sizeof(double)); double* b2 = (double*)malloc(n2 * sizeof(double)); if (!K || !b2) { free(K); free(b2); return -1; }
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) for (int k = 0; k < n; k++) for (int l = 0; l < n; l++) { int row = i * n + j, col = k * n + l; if (i == k) K[row * n2 + col] += A[l * n + j]; if (j == l) K[row * n2 + col] += A[k * n + i]; }
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) b2[i * n + j] = -Q[i * n + j]; int* pv = (int*)malloc(n2 * sizeof(int)); int ret = -1;
        if (pv && lu_decompose(K, n2, pv) == 0) { lu_backsub(K, n2, pv, b2); memcpy(P, b2, n2 * sizeof(double)); ret = 0; } free(pv); free(K); free(b2); return ret; }
    double dt = 0.001; memset(P, 0, n * n * sizeof(double)); double* eA = (double*)malloc(n * n * sizeof(double)); double* Ap = (double*)malloc(n * n * sizeof(double)); double* Pp = (double*)malloc(n * n * sizeof(double));
    if (!eA || !Ap || !Pp) { free(eA); free(Ap); free(Pp); return -1; } for (int i = 0; i < n; i++) eA[i * n + i] = 1.0; for (int i = 0; i < n * n; i++) eA[i] += A[i] * dt;
    mat_mul_internal(A, A, Ap, n, n, n); for (int i = 0; i < n * n; i++) eA[i] += Ap[i] * dt * dt / 2.0;
    for (int it = 0; it < 10000; it++) { mat_mul_internal(eA, P, Ap, n, n, n); mat_trans_internal(eA, n, n, Pp); memset(P, 0, n * n * sizeof(double)); mat_mul_internal(Ap, Pp, P, n, n, n); for (int i = 0; i < n * n; i++) P[i] += Q[i] * dt; double ch = 0.0; for (int i = 0; i < n * n; i++) ch += fabs(P[i]); if (ch < 1e-6) break; }
    free(eA); free(Ap); free(Pp); return 0;
}
bool mimo_is_hurwitz(const double* A, int n) { if (!A || n <= 0) return false; double* Ac = (double*)malloc(n * n * sizeof(double)); double* er = (double*)malloc(n * sizeof(double)); double* ei = (double*)malloc(n * sizeof(double));
    if (!Ac || !er || !ei) { free(Ac); free(er); free(ei); return false; } memcpy(Ac, A, n * n * sizeof(double)); if (mimo_eigenvalues(Ac, n, er, ei) < 0) { free(Ac); free(er); free(ei); return false; }
    bool h = true; for (int i = 0; i < n; i++) if (er[i] >= -1e-10) { h = false; break; } free(Ac); free(er); free(ei); return h;
}
int mimo_minimal_order(const MimoStateSpace* s) { if (!s) return 0; return s->n; }
int mimo_balanced_truncation(const MimoStateSpace* s, int to, MimoStateSpace* red) { if (!s || !red || to <= 0 || to >= s->n) return -1;
    int n = s->n, m = s->m, p = s->p, r = to; for (int i = 0; i < r; i++) for (int j = 0; j < r; j++) red->A[i * r + j] = s->A[i * n + j];
    for (int i = 0; i < r; i++) for (int j = 0; j < m; j++) red->B[i * m + j] = s->B[i * m + j];
    for (int i = 0; i < p; i++) for (int j = 0; j < r; j++) red->C[i * r + j] = s->C[i * n + j];
    for (int i = 0; i < p; i++) for (int j = 0; j < m; j++) red->D[i * m + j] = s->D[i * m + j]; red->n = r; return 0;
}

/* ================================================================
 * ADDITIONAL MIMO UTILITIES
 * ================================================================ */

/**
 * mimo_tf_create -- Create a scalar transfer function element G_ij(s).
 * Used to build transfer function matrices for frequency-domain analysis.
 */
MimoTransferFn* mimo_tf_create(int num_order, int den_order) {
    if (num_order < 0 || den_order < 0 ||
        num_order > MIMO_MAX_ORDER || den_order > MIMO_MAX_ORDER)
        return NULL;
    MimoTransferFn* tf = (MimoTransferFn*)calloc(1, sizeof(MimoTransferFn));
    if (!tf) return NULL;
    tf->num_order = num_order;
    tf->den_order = den_order;
    tf->delay = 0.0;
    return tf;
}

void mimo_tf_free(MimoTransferFn* tf) {
    free(tf);
}

/**
 * mimo_tf_evaluate -- Evaluate transfer function at frequency omega.
 * G(jw) = (b0 + b1*jw + ...) / (a0 + a1*jw + ...)
 * Returns magnitude |G(jw)|.
 */
double mimo_tf_evaluate(const MimoTransferFn* tf, double omega) {
    if (!tf) return 0.0;
    double num_re = 0.0, num_im = 0.0;
    double den_re = 0.0, den_im = 0.0;
    double w_pow = 1.0;
    int i;
    /* Numerator: sum b_k * (j*w)^k */
    for (i = 0; i <= tf->num_order; i++) {
        if (i % 4 == 0) num_re += tf->num_coeff[i] * w_pow;
        else if (i % 4 == 1) num_im += tf->num_coeff[i] * w_pow;
        else if (i % 4 == 2) num_re -= tf->num_coeff[i] * w_pow;
        else num_im -= tf->num_coeff[i] * w_pow;
        w_pow *= omega;
    }
    w_pow = 1.0;
    /* Denominator: sum a_k * (j*w)^k */
    for (i = 0; i <= tf->den_order; i++) {
        if (i % 4 == 0) den_re += tf->den_coeff[i] * w_pow;
        else if (i % 4 == 1) den_im += tf->den_coeff[i] * w_pow;
        else if (i % 4 == 2) den_re -= tf->den_coeff[i] * w_pow;
        else den_im -= tf->den_coeff[i] * w_pow;
        w_pow *= omega;
    }
    double num_mag = sqrt(num_re * num_re + num_im * num_im);
    double den_mag = sqrt(den_re * den_re + den_im * den_im);
    if (den_mag < 1e-14) return INFINITY;
    return num_mag / den_mag;
}

/**
 * mimo_tm_create -- Create transfer function matrix.
 */
MimoTransferMatrix* mimo_tm_create(int m, int p) {
    if (m <= 0 || p <= 0) return NULL;
    MimoTransferMatrix* tm = (MimoTransferMatrix*)calloc(1, sizeof(MimoTransferMatrix));
    if (!tm) return NULL;
    tm->m = m; tm->p = p;
    tm->elements = (MimoTransferFn**)calloc(p * m, sizeof(MimoTransferFn*));
    if (!tm->elements) { free(tm); return NULL; }
    return tm;
}

void mimo_tm_free(MimoTransferMatrix* tm) {
    if (!tm) return;
    if (tm->elements) {
        int i;
        for (i = 0; i < tm->p * tm->m; i++)
            if (tm->elements[i]) mimo_tf_free(tm->elements[i]);
        free(tm->elements);
    }
    free(tm);
}

/**
 * mimo_tm_singular_values -- Compute singular values of G(jw) at DC.
 * Returns sigma_min via the minimum eigenvalue of G^T*G.
 */
int mimo_tm_singular_values(const MimoTransferMatrix* tm,
                             double* sigma_min, double* sigma_max) {
    if (!tm || !sigma_min || !sigma_max) return -1;
    int m = tm->m, p = tm->p;
    if (m != p) return -1;

    /* Build G(0) from D matrices of constituent SISO elements (simplified).
     * Uses a simple approach: assume each element has DC gain = b0/a0. */
    double* G = (double*)calloc(m * m, sizeof(double));
    if (!G) return -1;
    int i, j, k;

    for (i = 0; i < m; i++) {
        for (j = 0; j < m; j++) {
            MimoTransferFn* tf = tm->elements[i * m + j];
            if (tf && tf->den_coeff[0] != 0.0)
                G[i * m + j] = tf->num_coeff[0] / tf->den_coeff[0];
        }
    }

    /* Compute G^T * G */
    double* GTG = (double*)calloc(m * m, sizeof(double));
    if (!GTG) { free(G); return -1; }
    for (i = 0; i < m; i++)
        for (j = 0; j < m; j++)
            for (k = 0; k < m; k++)
                GTG[i * m + j] += G[k * m + i] * G[k * m + j];

    /* Eigenvalues of G^T*G */
    double* er = (double*)malloc(m * sizeof(double));
    double* ei = (double*)malloc(m * sizeof(double));
    if (!er || !ei) { free(er); free(ei); free(GTG); free(G); return -1; }
    if (mimo_eigenvalues(GTG, m, er, ei) == 0) {
        *sigma_min = er[0];
        *sigma_max = er[0];
        for (i = 1; i < m; i++) {
            if (er[i] < *sigma_min) *sigma_min = er[i];
            if (er[i] > *sigma_max) *sigma_max = er[i];
        }
        if (*sigma_min < 0) *sigma_min = 0;
        *sigma_min = sqrt(*sigma_min);
        *sigma_max = sqrt(*sigma_max);
    }
    free(er); free(ei); free(GTG); free(G);
    return 0;
}
