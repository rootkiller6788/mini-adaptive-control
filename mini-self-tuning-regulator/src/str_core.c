#include "str_core.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
/* =========================================================================
 * Core Self-Tuning Regulator -- Full Implementation
 * Astrom & Wittenmark (1973, 2013) Adaptive Control, 2nd Ed.
 * Ljung (1999) System Identification
 * ========================================================================= */

/* ==================================================================
 * POLYNOMIAL OPERATIONS -- Astrom & Wittenmark Ch.2
 * ================================================================== */

STRPolynomial str_poly_create(int deg, const double* coeff, bool monic) {
    STRPolynomial p; memset(&p,0,sizeof(p));
    if (deg<0) deg=0;
    if (deg>STR_MAX_ORDER) deg=STR_MAX_ORDER;
    p.degree=deg; p.is_monic=monic;
    for (int i=0;i<=deg&&i<=STR_MAX_ORDER;i++)
        p.coeff[i]=coeff?coeff[i]:0.0;
    if (monic&&deg>=0&&fabs(p.coeff[deg])<STR_EPSILON)
        p.coeff[deg]=1.0;
    return p;
}

void str_poly_set_coeff(STRPolynomial* p, int idx, double val) {
    if (!p||idx<0||idx>STR_MAX_ORDER) return;
    p->coeff[idx]=val;
    if (idx>p->degree&&fabs(val)>STR_EPSILON) p->degree=idx;
    if (idx==p->degree&&fabs(val)<STR_EPSILON)
        while (p->degree>0&&fabs(p->coeff[p->degree])<STR_EPSILON) p->degree--;
}

double str_poly_get_coeff(const STRPolynomial* p, int idx) {
    return (!p||idx<0||idx>p->degree)?0.0:p->coeff[idx];
}

/* Horner evaluation: O(n), numerically stable */
double str_poly_eval(const STRPolynomial* p, double z) {
    if (!p||p->degree<0) return 0.0;
    double r=p->coeff[p->degree];
    for (int i=p->degree-1;i>=0;i--) r=r*z+p->coeff[i];
    return r;
}

STRPolynomial str_poly_add(const STRPolynomial* a, const STRPolynomial* b) {
    STRPolynomial r; memset(&r,0,sizeof(r));
    if (!a||!b) return r;
    int md=(a->degree>b->degree)?a->degree:b->degree;
    if (md>STR_MAX_ORDER) md=STR_MAX_ORDER;
    r.degree=md;
    for (int i=0;i<=md;i++)
        r.coeff[i]=((i<=a->degree)?a->coeff[i]:0.0)+((i<=b->degree)?b->coeff[i]:0.0);
    r.degree=str_poly_degree_effective(&r);
    return r;
}

STRPolynomial str_poly_sub(const STRPolynomial* a, const STRPolynomial* b) {
    STRPolynomial r; memset(&r,0,sizeof(r));
    if (!a||!b) return r;
    int md=(a->degree>b->degree)?a->degree:b->degree;
    if (md>STR_MAX_ORDER) md=STR_MAX_ORDER;
    r.degree=md;
    for (int i=0;i<=md;i++)
        r.coeff[i]=((i<=a->degree)?a->coeff[i]:0.0)-((i<=b->degree)?b->coeff[i]:0.0);
    r.degree=str_poly_degree_effective(&r);
    return r;
}

/* Convolution: c_k = sum_{i+j=k} a_i * b_j */
STRPolynomial str_poly_mul(const STRPolynomial* a, const STRPolynomial* b) {
    STRPolynomial r; memset(&r,0,sizeof(r));
    if (!a||!b) return r;
    int dr=a->degree+b->degree;
    if (dr>STR_MAX_ORDER) dr=STR_MAX_ORDER;
    r.degree=dr;
    for (int i=0;i<=a->degree;i++) {
        if (fabs(a->coeff[i])<STR_EPSILON) continue;
        for (int j=0;j<=b->degree;j++) {
            int k=i+j;
            if (k>STR_MAX_ORDER) break;
            r.coeff[k]+=a->coeff[i]*b->coeff[j];
        }
    }
    r.degree=str_poly_degree_effective(&r);
    return r;
}

STRPolynomial str_poly_scale(const STRPolynomial* a, double s) {
    STRPolynomial r; memset(&r,0,sizeof(r));
    if (!a) return r;
    r.degree=a->degree; r.is_monic=false;
    for (int i=0;i<=a->degree&&i<=STR_MAX_ORDER;i++)
        r.coeff[i]=a->coeff[i]*s;
    r.degree=str_poly_degree_effective(&r);
    return r;
}

/* Reverse coefficients: p_rev(z) = z^deg * p(z^{-1}) */
STRPolynomial str_poly_reciprocal(const STRPolynomial* a) {
    STRPolynomial r; memset(&r,0,sizeof(r));
    if (!a||a->degree<0) return r;
    r.degree=a->degree;
    for (int i=0;i<=a->degree&&i<=STR_MAX_ORDER;i++)
        r.coeff[i]=a->coeff[a->degree-i];
    return r;
}

/* Companion matrix + QR iteration -- roots of polynomial
 * Based on: Moler & Van Loan (2003), Parlett (1998) */
void str_poly_roots(const STRPolynomial* p, double* real, double* imag, int maxr) {
    if (!p||p->degree<=0||!real||!imag||maxr<=0) return;
    int n=p->degree; if (n>maxr) n=maxr;
    if (n>STR_MAX_ORDER) n=STR_MAX_ORDER;
    double an=p->coeff[n];
    if (fabs(an)<STR_EPSILON) {
        for (int i=0;i<n;i++) {real[i]=0.0;imag[i]=0.0;}
        return;
    }
    double H[STR_MAX_ORDER][STR_MAX_ORDER];
    memset(H,0,sizeof(H));
    for (int i=0;i<n-1;i++) H[i+1][i]=1.0;
    for (int i=0;i<n;i++) H[i][n-1]=-p->coeff[i]/an;
    for (int iter=0;iter<300;iter++) {
        bool done=true;
        for (int i=0;i<n-1;i++)
            if (fabs(H[i+1][i])>1e-12*(fabs(H[i][i])+fabs(H[i+1][i+1])+1.0))
                {done=false;break;}
        if (done) break;
        for (int m=n-1;m>0;m--) {
            if (fabs(H[m][m-1])<1e-12*(fabs(H[m-1][m-1])+fabs(H[m][m])+1.0))
                continue;
            double tr=H[m-1][m-1]+H[m][m];
            double dt=H[m-1][m-1]*H[m][m]-H[m-1][m]*H[m][m-1];
            double disc=tr*tr-4.0*dt;
            double mu=(disc>=0)?(tr+sqrt(disc))/2.0:tr/2.0;
            double x=H[0][0]-mu, z=H[1][0];
            for (int k=0;k<n-1;k++) {
                double rv=sqrt(x*x+z*z);
                if (rv<STR_EPSILON) break;
                double c=x/rv, s=z/rv, e1, e2;
                for (int col=k;col<n;col++) {
                    e1=H[k][col]; e2=(k+1<n)?H[k+1][col]:0.0;
                    H[k][col]=c*e1+s*e2;
                    if (k+1<n) H[k+1][col]=-s*e1+c*e2;
                }
                for (int row=0;row<=k+1&&row<n;row++) {
                    e1=H[row][k]; e2=(k+1<n)?H[row][k+1]:0.0;
                    H[row][k]=c*e1+s*e2;
                    if (k+1<n) H[row][k+1]=-s*e1+c*e2;
                }
                if (k+1<n) {x=H[k+1][k]; z=(k+2<n)?H[k+2][k]:0.0;}
            }
            break;
        }
    }
    int idx=0;
    for (int i=0;i<n&&idx<maxr;) {
        if (i<n-1&&fabs(H[i+1][i])>1e-8) {
            double a11=H[i][i],a12=H[i][i+1],a21=H[i+1][i],a22=H[i+1][i+1];
            double tr2=a11+a22,dt2=a11*a22-a12*a21,dsc2=tr2*tr2-4.0*dt2;
            if (dsc2<0) {
                real[idx]=tr2/2.0;imag[idx]=sqrt(-dsc2)/2.0;idx++;
                if (idx<maxr){real[idx]=tr2/2.0;imag[idx]=-sqrt(-dsc2)/2.0;idx++;}
            } else {
                real[idx]=(tr2+sqrt(dsc2))/2.0;imag[idx]=0.0;idx++;
                if (idx<maxr){real[idx]=(tr2-sqrt(dsc2))/2.0;imag[idx]=0.0;idx++;}
            }
            i+=2;
        } else {real[idx]=H[i][i];imag[idx]=0.0;idx++;i++;}
    }
}

/* Routh-Hurwitz stability criterion (continuous-time) */
bool str_poly_is_stable(const STRPolynomial* p) {
    if (!p||p->degree<=0) return true;
    int n=p->degree;
    if (n>STR_MAX_ORDER) n=STR_MAX_ORDER;
    double R[STR_MAX_ORDER+1][STR_MAX_ORDER+1];
    memset(R,0,sizeof(R));
    int c0=0,c1=0;
    for (int i=0;i<=n;i++) {
        if (i%2==0) R[0][c0++]=p->coeff[n-i];
        else        R[1][c1++]=p->coeff[n-i];
    }
    int cols=(n+1)/2+1;
    for (int i=2;i<=n;i++)
        for (int j=0;j<cols-1;j++) {
            if (fabs(R[i-1][0])<STR_EPSILON) return false;
            R[i][j]=(R[i-1][0]*R[i-2][j+1]-R[i-2][0]*R[i-1][j+1])/R[i-1][0];
        }
    for (int i=0;i<=n;i++)
        if (R[i][0]<=-STR_EPSILON) return false;
    return true;
}

/* Jury stability criterion (discrete-time Schur) */
bool str_poly_is_schur(const STRPolynomial* p) {
    if (!p||p->degree<=0) return true;
    int n=p->degree;
    /* Condition 1: |a_0| < a_n (a_n > 0 for monic) */
    if (fabs(p->coeff[0])>=fabs(p->coeff[n])-STR_EPSILON) return false;
    /* Condition 2: P(1) > 0 */
    if (str_poly_eval(p,1.0)<=STR_EPSILON) return false;
    /* Condition 3: (-1)^n * P(-1) > 0 */
    if (((n%2==0)?1.0:-1.0)*str_poly_eval(p,-1.0)<=STR_EPSILON) return false;
    double tab[2][STR_MAX_ORDER+1];
    for (int i=0;i<=n;i++) tab[0][i]=p->coeff[i];
    int cur=0;
    for (int k=n;k>=2;k--) {
        int nx=1-cur;
        double alpha=tab[cur][k]/tab[cur][0];
        if (fabs(alpha)>=1.0) return false;
        for (int i=0;i<k;i++) tab[nx][i]=tab[cur][i]-alpha*tab[cur][k-i];
        if (fabs(tab[nx][0])<=fabs(tab[nx][k-1])) return false;
        cur=nx;
    }
    return true;
}

void str_poly_print(const STRPolynomial* p, const char* name) {
    if (!p){printf("NULL\n");return;}
    printf("%s(z) = ",name?name:"P");
    bool first=true;
    for (int i=p->degree;i>=0;i--) {
        double c=p->coeff[i];
        if (fabs(c)<STR_EPSILON&&i!=0) continue;
        if (!first) printf(c>=0?" + ":" - ");
        else if (c<0) printf("-");
        double ac=fabs(c);
        if (i==0||fabs(ac-1.0)>STR_EPSILON) printf("%.4g",ac);
        else if (i==0) printf("%.4g",ac);
        if (i>0) printf("z");
        if (i>1) printf("^%d",i);
        first=false;
    }
    if (first) printf("0");
    printf("\n");
}

STRPolynomial str_poly_from_roots(const double* real, const double* imag, int n) {
    STRPolynomial p; memset(&p,0,sizeof(p));
    if (n<=0){p.coeff[0]=1.0;p.degree=0;return p;}
    p.coeff[0]=1.0;p.degree=0;
    for (int k=0;k<n;k++) {
        if (imag[k]<-STR_EPSILON) continue;
        STRPolynomial fac; memset(&fac,0,sizeof(fac));
        if (fabs(imag[k])>STR_EPSILON) {
            fac.degree=2;
            fac.coeff[0]=real[k]*real[k]+imag[k]*imag[k];
            fac.coeff[1]=-2.0*real[k];
            fac.coeff[2]=1.0;
        } else {
            fac.degree=1;
            fac.coeff[0]=-real[k];
            fac.coeff[1]=1.0;
        }
        p=str_poly_mul(&p,&fac);
    }
    return p;
}

int str_poly_degree_effective(const STRPolynomial* p) {
    if (!p) return 0;
    int d=p->degree;
    while (d>0&&fabs(p->coeff[d])<STR_EPSILON) d--;
    return d;
}

void str_poly_normalize(STRPolynomial* p) {
    if (!p||p->degree<0) return;
    double ld=p->coeff[p->degree];
    if (fabs(ld)<STR_EPSILON) {
        p->degree=str_poly_degree_effective(p);
        ld=p->coeff[p->degree];
    }
    if (fabs(ld)<STR_EPSILON) return;
    for (int i=0;i<=p->degree;i++) p->coeff[i]/=ld;
    p->coeff[p->degree]=1.0;
    p->is_monic=true;
}

/* ==================================================================
 * ARMAX MODEL OPERATIONS
 * ================================================================== */

STRARMAXModel str_armax_create(int na, int nb, int nc, int delay,
    const double* a, const double* b, const double* c) {
    STRARMAXModel m; memset(&m,0,sizeof(m));
    m.na=(na>=0&&na<=STR_MAX_ORDER)?na:0;
    m.nb=(nb>=0&&nb<=STR_MAX_ORDER)?nb:0;
    m.nc=(nc>=0&&nc<=STR_MAX_ORDER)?nc:0;
    m.delay=(delay>=1)?delay:1;
    if (a) memcpy(m.a,a,(m.na+1)*sizeof(double));
    else {m.a[0]=1.0;}
    if (b) memcpy(m.b,b,(m.nb+1)*sizeof(double));
    if (c) memcpy(m.c,c,(m.nc+1)*sizeof(double));
    else {m.c[0]=1.0;}
    return m;
}

void str_armax_to_regression(const STRARMAXModel* m, STRRegressionVector* phi,
    const double* yh, const double* uh, int t) {
    if (!m||!phi) return;
    int idx=0;
    for (int i=1;i<=m->na&&idx<STR_MAX_PARAMS;i++)
        phi->phi[idx++]=(t-i>=0)?-yh[t-i]:0.0;
    for (int i=0;i<=m->nb&&idx<STR_MAX_PARAMS;i++)
        phi->phi[idx++]=(t-m->delay-i>=0)?uh[t-m->delay-i]:0.0;
    for (int i=1;i<=m->nc&&idx<STR_MAX_PARAMS;i++)
        phi->phi[idx++]=0.0;
    phi->dim=idx; phi->t=t;
}

double str_armax_simulate(const STRARMAXModel* m, const double* u, double noise,
    int t, double* yh) {
    if (!m) return 0.0;
    double yt=0.0;
    for (int i=1;i<=m->na;i++)
        if (t-i>=0&&yh) yt-=m->a[i]*yh[t-i];
    for (int i=0;i<=m->nb;i++)
        if (t-m->delay-i>=0&&u) yt+=m->b[i]*u[t-m->delay-i];
    yt+=noise;
    return yt;
}

bool str_armax_is_minimum_phase(const STRARMAXModel* m) {
    if (!m) return false;
    STRPolynomial B=str_poly_create(m->nb,m->b,false);
    return str_poly_is_schur(&B);
}

bool str_armax_is_stable(const STRARMAXModel* m) {
    if (!m) return false;
    if (fabs(m->a[0])<STR_EPSILON) return false;
    double am[STR_MAX_ORDER+1];
    for (int i=0;i<=m->na;i++) am[i]=m->a[i]/m->a[0];
    STRPolynomial A=str_poly_create(m->na,am,true);
    return str_poly_is_schur(&A);
}

void str_armax_print(const STRARMAXModel* m) {
    if (!m){printf("NULL ARMAX\n");return;}
    printf("ARMAX: na=%d nb=%d nc=%d delay=%d\n",m->na,m->nb,m->nc,m->delay);
    STRPolynomial A=str_poly_create(m->na,m->a,false);
    STRPolynomial B=str_poly_create(m->nb,m->b,false);
    STRPolynomial C=str_poly_create(m->nc,m->c,false);
    str_poly_print(&A,"A");str_poly_print(&B,"B");str_poly_print(&C,"C");
}

void str_armax_impulse_response(const STRARMAXModel* m, double* g, int N) {
    if (!m||!g||N<=0) return;
    double* yb=calloc(N,sizeof(double));
    double* ub=calloc(N,sizeof(double));
    if (!yb||!ub){free(yb);free(ub);return;}
    ub[0]=1.0;
    for (int t=0;t<N;t++){yb[t]=str_armax_simulate(m,ub,0.0,t,yb);g[t]=yb[t];}
    free(yb);free(ub);
}

void str_armax_step_response(const STRARMAXModel* m, double* s, int N) {
    if (!m||!s||N<=0) return;
    double* yb=calloc(N,sizeof(double));
    double* ub=calloc(N,sizeof(double));
    if (!yb||!ub){free(yb);free(ub);return;}
    for (int t=0;t<N;t++) ub[t]=1.0;
    for (int t=0;t<N;t++){yb[t]=str_armax_simulate(m,ub,0.0,t,yb);s[t]=yb[t];}
    free(yb);free(ub);
}

/* ==================================================================
 * REGRESSION VECTOR
 * ================================================================== */

STRRegressionVector str_reg_create(int dim) {
    STRRegressionVector rv; memset(&rv,0,sizeof(rv));
    rv.dim=(dim>0&&dim<=STR_MAX_PARAMS)?dim:0;
    rv.t=0;
    return rv;
}

void str_reg_update(STRRegressionVector* rv, double y_old, double u_old) {
    if (!rv||rv->dim<1) return;
    for (int i=rv->dim-1;i>1;i--) rv->phi[i]=rv->phi[i-2];
    rv->phi[0]=-y_old; rv->phi[1]=u_old; rv->t++;
}

void str_reg_from_history(STRRegressionVector* rv, const double* yh, const double* uh,
    int na, int nb, int delay, int t) {
    if (!rv||!yh||!uh) return;
    int idx=0;
    for (int i=1;i<=na&&idx<rv->dim;i++)
        rv->phi[idx++]=(t-i>=0)?-yh[t-i]:0.0;
    for (int i=0;i<=nb&&idx<rv->dim;i++)
        rv->phi[idx++]=(t-delay-i>=0)?uh[t-delay-i]:0.0;
    rv->dim=idx; rv->t=t;
}

void str_reg_print(const STRRegressionVector* rv) {
    if (!rv){printf("NULL regressor\n");return;}
    printf("Regressor[t=%d,dim=%d]: [",rv->t,rv->dim);
    for (int i=0;i<rv->dim;i++) printf("%.4g%s",rv->phi[i],(i<rv->dim-1)?", ":"");
    printf("]\n");
}

/* ==================================================================
 * PARAMETER ESTIMATOR -- RLS core (Ljung 1999, Astrom & Wittenmark Ch.3)
 * ================================================================== */

STRParameterEstimator str_estimator_create(int dim, double lambda) {
    STRParameterEstimator e; memset(&e,0,sizeof(e));
    e.dim=(dim>0&&dim<=STR_MAX_PARAMS)?dim:0;
    e.lambda=(lambda>0.0&&lambda<=1.0)?lambda:STR_DEFAULT_LAMBDA;
    e.sigma=1.0; e.t=0;
    for (int i=0;i<e.dim;i++) e.P[i*e.dim+i]=STR_DEFAULT_DELTA;
    return e;
}

void str_estimator_reset(STRParameterEstimator* est, double init_cov) {
    if (!est) return;
    memset(est->theta,0,sizeof(est->theta));
    memset(est->P,0,sizeof(est->P));
    memset(est->K,0,sizeof(est->K));
    est->t=0; est->prediction_error=0.0;
    for (int i=0;i<est->dim;i++) est->P[i*est->dim+i]=init_cov;
}

void str_estimator_set_lambda(STRParameterEstimator* est, double lambda) {
    if (est&&lambda>0.0&&lambda<=1.0) est->lambda=lambda;
}

void str_estimator_update(STRParameterEstimator* est, const STRRegressionVector* phi, double y) {
    /* Standard RLS: K = P*phi/(lambda+phi'*P*phi), theta += K*(y-phi'*theta) */
    if (!est||!phi||phi->dim!=est->dim) return;
    int d=est->dim;
    double yhat=str_vector_dot(phi->phi,est->theta,d);
    double e=y-yhat; est->prediction_error=e;
    double Pp[STR_MAX_PARAMS]; memset(Pp,0,sizeof(Pp));
    for (int i=0;i<d;i++)
        for (int j=0;j<d;j++)
            Pp[i]+=est->P[i*d+j]*phi->phi[j];
    double den=est->lambda;
    for (int i=0;i<d;i++) den+=phi->phi[i]*Pp[i];
    if (fabs(den)>STR_EPSILON) {
        for (int i=0;i<d;i++) est->K[i]=Pp[i]/den;
        for (int i=0;i<d;i++) est->theta[i]+=est->K[i]*e;
        for (int i=0;i<d;i++)
            for (int j=0;j<d;j++)
                est->P[i*d+j]=(est->P[i*d+j]-est->K[i]*Pp[j])/est->lambda;
    }
    est->t++;
}

void str_estimator_get_parameters(const STRParameterEstimator* est, double* out) {
    if (est&&out) memcpy(out,est->theta,est->dim*sizeof(double));
}

void str_estimator_print(const STRParameterEstimator* est) {
    if (!est){printf("NULL estimator\n");return;}
    printf("Estimator[t=%d,dim=%d,lambda=%.4f,e=%.6f]\n theta: [",
        est->t,est->dim,est->lambda,est->prediction_error);
    for (int i=0;i<est->dim;i++)
        printf("%.4g%s",est->theta[i],(i<est->dim-1)?", ":"");
    printf("]\n trace(P)=%.4g\n",str_estimator_trace_P(est));
}

double str_estimator_trace_P(const STRParameterEstimator* est) {
    if (!est) return 0.0;
    double tr=0.0;
    for (int i=0;i<est->dim;i++) tr+=est->P[i*est->dim+i];
    return tr;
}

/* ==================================================================
 * SELF-TUNING REGULATOR SYSTEM
 * ================================================================== */

STRSelfTuningRegulator str_create(int na,int nb,int nc,int delay,int method,
    bool expl,double Ts,double lambda) {
    STRSelfTuningRegulator s; memset(&s,0,sizeof(s));
    s.model.na=na; s.model.nb=nb; s.model.nc=nc; s.model.delay=delay;
    s.model.a[0]=1.0; s.model.b[0]=0.0; s.model.c[0]=1.0;
    s.design_method=method; s.is_explicit=expl; s.sample_time=Ts; s.t=0;
    s.y=0.0; s.u=0.0; s.y_ref=0.0; s.cost=0.0;
    int np=na+nb+1;
    s.estimator=str_estimator_create(np,lambda);
    memset(&s.controller,0,sizeof(s.controller));
    s.anti_windup=true; s.u_min=-1e10; s.u_max=1e10;
    s.lambda_forgetting=lambda; s.sigma_eps=1.0;
    return s;
}

void str_reset(STRSelfTuningRegulator* s, double init_cov) {
    if (!s) return;
    str_estimator_reset(&s->estimator,init_cov);
    memset(&s->controller,0,sizeof(s->controller));
    s->t=0; s->y=0.0; s->u=0.0; s->y_ref=0.0; s->cost=0.0;
}

void str_set_reference(STRSelfTuningRegulator* s, double yr) {
    if (s) s->y_ref=yr;
}

void str_set_control_limits(STRSelfTuningRegulator* s, double umin, double umax) {
    if (s) {s->u_min=umin; s->u_max=umax;}
}

double str_apply_anti_windup(STRSelfTuningRegulator* s, double uraw) {
    return s?str_saturate(uraw,s->u_min,s->u_max):0.0;
}

void str_print_state(const STRSelfTuningRegulator* s) {
    if (!s){printf("NULL STR\n");return;}
    printf("=== STR [t=%d] ===\n",s->t);
    printf("y=%.6f u=%.6f yref=%.6f cost=%.6f\n",s->y,s->u,s->y_ref,s->cost);
    printf("method=%d explicit=%d Ts=%.4f\n",s->design_method,s->is_explicit,s->sample_time);
    printf("limits: u in [%.4f, %.4f]\n",s->u_min,s->u_max);
    str_estimator_print(&s->estimator);
}

void str_update_controller_from_model(STRSelfTuningRegulator* s) {
    if (!s) return;
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&s->estimator,theta);
    int na=s->model.na, nb=s->model.nb;
    for (int i=0;i<=na&&i<=STR_MAX_ORDER;i++)
        s->model.a[i]=(i==0)?1.0:-theta[i-1];
    for (int i=0;i<=nb&&i<=STR_MAX_ORDER;i++)
        s->model.b[i]=theta[na+i];
}

void str_extract_model_from_estimator(STRSelfTuningRegulator* s) {
    if (!s) return;
    double theta[STR_MAX_PARAMS];
    str_estimator_get_parameters(&s->estimator,theta);
    int na=s->model.na, nb=s->model.nb, nc=s->model.nc;
    for (int i=0;i<=na&&i<=STR_MAX_ORDER;i++)
        s->model.a[i]=(i==0)?1.0:-theta[i-1];
    int off=na;
    for (int i=0;i<=nb&&i<=STR_MAX_ORDER;i++)
        s->model.b[i]=theta[off+i];
    off+=nb+1;
    for (int i=0;i<=nc&&i<=STR_MAX_ORDER;i++)
        s->model.c[i]=(i==0)?1.0:theta[off+i-1];
}

/* ==================================================================
 * PERFORMANCE METRICS
 * ================================================================== */

STRPerformance str_perf_create(void) {
    STRPerformance p; memset(&p,0,sizeof(p)); return p;
}

void str_perf_update(STRPerformance* p, double y, double yr, double u, int t) {
    if (!p) return;
    double e=yr-y, ae=fabs(e);
    p->ise+=e*e; p->iae+=ae; p->itae+=(t+1)*ae; p->isu+=u*u;
    p->steady_state_error=e; p->total_steps=t+1;
}

void str_perf_print(const STRPerformance* p) {
    if (!p){printf("NULL performance\n");return;}
    printf("Perf: ISE=%.6f IAE=%.6f ITAE=%.6f ISU=%.6f\n",
        p->ise,p->iae,p->itae,p->isu);
    printf("  sse=%.6f steps=%d\n",p->steady_state_error,p->total_steps);
}

double str_perf_compute_ise(const double* e, int n) {
    double s=0.0;
    for (int i=0;i<n;i++) s+=e[i]*e[i];
    return s;
}

double str_perf_compute_iae(const double* e, int n) {
    double s=0.0;
    for (int i=0;i<n;i++) s+=fabs(e[i]);
    return s;
}

double str_perf_compute_itae(const double* e, int n) {
    double s=0.0;
    for (int i=0;i<n;i++) s+=(i+1)*fabs(e[i]);
    return s;
}

void str_perf_reset(STRPerformance* p) {
    if (p) memset(p,0,sizeof(STRPerformance));
}

/* ==================================================================
 * UTILITY FUNCTIONS
 * ================================================================== */

double str_saturate(double v, double mn, double mx) {
    return (v<mn)?mn:((v>mx)?mx:v);
}

double str_sgn(double x) {
    return (x>STR_EPSILON)?1.0:((x<-STR_EPSILON)?-1.0:0.0);
}

void str_delay_shift(double* buf, int len, double new_val) {
    if (!buf||len<=0) return;
    for (int i=len-1;i>0;i--) buf[i]=buf[i-1];
    buf[0]=new_val;
}

bool str_is_finite(double x) { return isfinite(x); }

void str_vector_scale(double* v, int n, double s) {
    if (v) for (int i=0;i<n;i++) v[i]*=s;
}

double str_vector_dot(const double* a, const double* b, int n) {
    if (!a||!b) return 0.0;
    double d=0.0;
    for (int i=0;i<n;i++) d+=a[i]*b[i];
    return d;
}

void str_matrix_vector_mul(const double* M, const double* v, double* out,
    int rows, int cols) {
    if (!M||!v||!out) return;
    for (int i=0;i<rows;i++) {
        out[i]=0.0;
        for (int j=0;j<cols;j++) out[i]+=M[i*cols+j]*v[j];
    }
}

void str_vector_sub(const double* a, const double* b, double* out, int n) {
    if (a&&b&&out)
        for (int i=0;i<n;i++) out[i]=a[i]-b[i];
}

double str_vector_norm(const double* v, int n) {
    if (!v) return 0.0;
    double s=0.0;
    for (int i=0;i<n;i++) s+=v[i]*v[i];
    return sqrt(s);
}

/* ==================================================================
 * DIOPHANTINE EQUATION SOLVER
 * A*R + B*S = Am*Ao via Sylvester matrix + Gaussian elimination
 * ================================================================== */

STRDiophantine str_diophantine_solve(const STRPolynomial* A, const STRPolynomial* B,
    const STRPolynomial* Am, const STRPolynomial* Ao) {
    STRDiophantine r; memset(&r,0,sizeof(r));
    if (!A||!B||!Am||!Ao) return r;
    int na=A->degree, nb=B->degree;
    int nr=nb, ns=na;
    if (nr<0) nr=0;
    if (ns<0) ns=0;
    STRPolynomial target=str_poly_mul(Am,Ao);
    int nT=target.degree, nu=(nr+1)+(ns+1);
    if (nu>STR_MAX_PARAMS) nu=STR_MAX_PARAMS;
    double M[STR_MAX_PARAMS*STR_MAX_PARAMS];
    double vrhs[STR_MAX_PARAMS];
    memset(M,0,sizeof(M)); memset(vrhs,0,sizeof(vrhs));
    int eqc=0;
    for (int k=0;k<=nT&&eqc<nu;k++) {
        vrhs[eqc]=(k<=target.degree)?target.coeff[k]:0.0;
        for (int i=0;i<=na&&i<=k;i++) {
            int ri=k-i;
            if (ri>=0&&ri<=nr) M[eqc*nu+ri]+=A->coeff[i];
        }
        for (int i=0;i<=nb&&i<=k;i++) {
            int si=k-i;
            if (si>=0&&si<=ns) M[eqc*nu+(nr+1)+si]+=B->coeff[i];
        }
        eqc++;
    }
    for (int c=0;c<eqc;c++) {
        int pr=c; double pv=fabs(M[c*nu+c]);
        for (int rr=c+1;rr<eqc;rr++) {
            double v=fabs(M[rr*nu+c]);
            if (v>pv){pv=v;pr=rr;}
        }
        if (pv<STR_EPSILON) continue;
        if (pr!=c) {
            for (int j=0;j<nu;j++) {
                double t=M[c*nu+j]; M[c*nu+j]=M[pr*nu+j]; M[pr*nu+j]=t;
            }
            double t=vrhs[c]; vrhs[c]=vrhs[pr]; vrhs[pr]=t;
        }
        for (int row=c+1;row<eqc;row++) {
            double f=M[row*nu+c]/M[c*nu+c];
            for (int j=c;j<nu;j++) M[row*nu+j]-=f*M[c*nu+j];
            vrhs[row]-=f*vrhs[c];
        }
    }
    double sol[STR_MAX_PARAMS]; memset(sol,0,sizeof(sol));
    for (int i=eqc-1;i>=0;i--) {
        if (fabs(M[i*nu+i])<STR_EPSILON){sol[i]=0.0;continue;}
        double s=vrhs[i];
        for (int j=i+1;j<eqc;j++) s-=M[i*nu+j]*sol[j];
        sol[i]=s/M[i*nu+i];
    }
    for (int i=0;i<=nr&&i<=STR_MAX_ORDER;i++) r.R.coeff[i]=sol[i];
    r.R.degree=nr;
    for (int i=0;i<=ns&&i<=STR_MAX_ORDER;i++) r.S.coeff[i]=sol[nr+1+i];
    r.S.degree=ns;
    r.T.coeff[0]=1.0; r.T.degree=0;
    if (Ao)
        for (int i=0;i<=Ao->degree&&i<=STR_MAX_ORDER;i++)
            r.A_o.coeff[i]=Ao->coeff[i];
    r.A_o.degree=Ao?Ao->degree:0;
    return r;
}
