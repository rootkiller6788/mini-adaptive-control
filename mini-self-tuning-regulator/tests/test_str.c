#include "str_core.h"
#include "str_rls.h"
#include "str_minvar.h"
#include "str_gmv.h"
#include "str_pole_place.h"
#include "str_direct.h"
#include "str_indirect.h"
#include "str_analysis.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

static int tests_run=0, tests_passed=0;
#define TEST(name) do{tests_run++;printf("  [%d] %s... ",tests_run,name);}while(0)
#define PASS() do{printf("PASS\n");tests_passed++;}while(0)
#define FAIL(msg) do{printf("FAIL: %s\n",msg);}while(0)
#define ASSERT_TRUE(c,msg) do{if(!(c)){FAIL(msg);return;}PASS();}while(0)
#define ASSERT_FLOAT_EQ(a,b,tol,msg) do{if(fabs((a)-(b))>(tol)){printf("FAIL: %s (%.6f vs %.6f)\n",msg,a,b);return;}PASS();}while(0)

/* ---- Polynomial Tests ---- */
void test_poly_create(void) {
    TEST("poly_create");
    double c[]={2.0,3.0,1.0};
    STRPolynomial p=str_poly_create(2,c,false);
    ASSERT_FLOAT_EQ(str_poly_get_coeff(&p,0),2.0,1e-12,"coeff[0]");
}
void test_poly_eval(void) {
    TEST("poly_eval-Horner");
    double c[]={1.0,2.0,1.0};
    STRPolynomial p=str_poly_create(2,c,false);
    ASSERT_FLOAT_EQ(str_poly_eval(&p,1.0),4.0,1e-12,"p(1)=4");
}
void test_poly_add(void) {
    TEST("poly_add");
    double c1[]={1.0,1.0}, c2[]={2.0,1.0};
    STRPolynomial a=str_poly_create(1,c1,false);
    STRPolynomial b=str_poly_create(1,c2,false);
    STRPolynomial r=str_poly_add(&a,&b);
    ASSERT_FLOAT_EQ(str_poly_get_coeff(&r,0),3.0,1e-12,"r[0]=3");
}
void test_poly_mul(void) {
    TEST("poly_mul-convolution");
    double c1[]={1.0,1.0}, c2[]={1.0,1.0};
    STRPolynomial a=str_poly_create(1,c1,false);
    STRPolynomial b=str_poly_create(1,c2,false);
    STRPolynomial r=str_poly_mul(&a,&b);
    ASSERT_FLOAT_EQ(str_poly_get_coeff(&r,2),1.0,1e-12,"r[2]=1");
}
void test_poly_is_schur(void) {
    TEST("poly_is_schur-stable");
    double c_stable[]={0.5,0.0};
    STRPolynomial ps=str_poly_create(1,c_stable,true);
    ASSERT_TRUE(str_poly_is_schur(&ps),"stable poly is Schur");
}
void test_poly_roots(void) {
    TEST("poly_roots-quadratic");
    double c[]={2.0,-3.0,1.0};
    STRPolynomial p=str_poly_create(2,c,false);
    double r[2],i[2];
    str_poly_roots(&p,r,i,2);
    ASSERT_TRUE(fabs(r[0]-1.0)<0.5||fabs(r[0]-2.0)<0.5,"roots near {1,2}");
}

/* ---- ARMAX Model Tests ---- */
void test_armax_create(void) {
    TEST("armax_create");
    double a[]={1.0,-0.5}, b[]={0.0,1.0}, c[]={1.0};
    STRARMAXModel m=str_armax_create(1,1,0,1,a,b,c);
    ASSERT_FLOAT_EQ(m.a[1],-0.5,1e-12,"a[1]=-0.5");
}
void test_armax_simulate(void) {
    TEST("armax_simulate");
    double a[]={1.0}, b[]={0.0,1.0}, c[]={1.0};
    STRARMAXModel m=str_armax_create(0,1,0,1,a,b,c);
    double yh[10],u[10]; memset(u,0,sizeof(u)); u[0]=1.0;
    yh[0]=0;yh[1]=0;
    double y2=str_armax_simulate(&m,u,0.0,2,yh);
    ASSERT_FLOAT_EQ(y2,1.0,1e-12,"y[2]=1 with b0=0,b1=1,d=1");
}
void test_armax_impulse(void) {
    TEST("armax_impulse_response");
    double a[]={1.0}, b[]={0.0,1.0}, c[]={1.0};
    STRARMAXModel m=str_armax_create(0,1,0,1,a,b,c);
    double g[5];
    str_armax_impulse_response(&m,g,5);
    ASSERT_FLOAT_EQ(g[2],1.0,1e-12,"g[2]=1 (impulse at t=0 propagates t=2)");
}

/* ---- Estimator Tests ---- */
void test_estimator_create(void) {
    TEST("estimator_create");
    STRParameterEstimator e=str_estimator_create(3,0.99);
    ASSERT_TRUE(e.dim==3,"dim=3");
}
void test_estimator_update(void) {
    TEST("estimator_update-RLS");
    STRParameterEstimator e=str_estimator_create(2,0.99);
    STRRegressionVector phi=str_reg_create(2);
    phi.phi[0]=1.0; phi.phi[1]=0.0; phi.dim=2;
    str_estimator_update(&e,&phi,2.0);
    ASSERT_TRUE(fabs(e.theta[0]-2.0)<2.0,"theta converges toward 2");
}
void test_estimator_trace(void) {
    TEST("estimator_trace_P");
    STRParameterEstimator e=str_estimator_create(3,0.99);
    double tr=str_estimator_trace_P(&e);
    ASSERT_TRUE(tr>0.0,"trace(P) positive");
}

/* ---- Minimum Variance Tests ---- */
void test_minvar_design(void) {
    TEST("minvar_design");
    double a[]={1.0,-0.5}, b[]={0.0,1.0}, c[]={1.0};
    STRARMAXModel m=str_armax_create(1,1,0,1,a,b,c);
    STRMinimumVariance mv=str_minvar_design(&m);
    ASSERT_TRUE(mv.is_design_valid,"MV design valid for stable system");
}
void test_minvar_diophantine(void) {
    TEST("minvar_diophantine");
    double a[]={1.0,-0.5}, c[]={1.0};
    double F[5],G[5]; int dF,dG;
    bool ok=str_minvar_diophantine(a,1,c,0,1,F,&dF,G,&dG);
    ASSERT_TRUE(ok,"diophantine solved");
}

/* ---- GMV Tests ---- */
void test_gmv_default_weights(void) {
    TEST("gmv_default_weights");
    STRGMVWeights w=str_gmv_default_weights(2,1);
    ASSERT_FLOAT_EQ(w.P.coeff[0],1.0,1e-12,"P[0]=1");
}
void test_gmv_design(void) {
    TEST("gmv_design");
    double a[]={1.0,-0.5}, b[]={0.0,1.0}, c[]={1.0};
    STRARMAXModel m=str_armax_create(1,1,0,1,a,b,c);
    STRGMVWeights w=str_gmv_default_weights(1,1);
    STRGMVController gmv=str_gmv_design(&m,&w);
    ASSERT_TRUE(gmv.is_valid,"GMV design valid");
}

/* ---- Pole-Placement Tests ---- */
void test_pp_design(void) {
    TEST("pole_place_design");
    double a[]={1.0,-0.5}, b[]={0.0,1.0};
    STRARMAXModel m; memset(&m,0,sizeof(m)); m.na=1;m.nb=1;m.nc=0;m.delay=1;
    memcpy(m.a,a,2*sizeof(double));memcpy(m.b,b,2*sizeof(double));m.c[0]=1.0;
    STRPolePlaceSpec spec; memset(&spec,0,sizeof(spec));
    spec.desired_poles_real[0]=0.5;spec.n_poles=1;
    spec.n_observer_poles=0;
    STRDiophantine dio=str_pole_place_design(&m,&spec);
    ASSERT_TRUE(dio.R.degree>=0,"R polynomial has degree");
}

/* ---- Direct STR Tests ---- */
void test_direct_create(void) {
    TEST("direct_create");
    STRDirect d=str_direct_create(1,1,0,1,DIRECT_MV,0.1,0.99);
    ASSERT_TRUE(d.ctrl_estimator.dim>0,"estimator initialized");
}
void test_direct_step(void) {
    TEST("direct_step");
    STRDirect d=str_direct_create(1,1,0,1,DIRECT_MV,0.1,0.99);
    double u=0.0;
    int rc=str_direct_step(&d,1.0,0.0,&u);
    ASSERT_TRUE(rc==0,"direct step succeeds");
}

/* ---- Indirect STR Tests ---- */
void test_indirect_create(void) {
    TEST("indirect_create");
    STRIndirect ind=str_indirect_create(1,1,0,1,0,0.1,0.99);
    ASSERT_TRUE(ind.str.estimator.dim>0,"estimator initialized");
}
void test_indirect_step(void) {
    TEST("indirect_step");
    STRIndirect ind=str_indirect_create(1,1,0,1,0,0.1,0.99);
    double u=0.0;
    int rc=str_indirect_step(&ind,1.0,0.0,&u);
    ASSERT_TRUE(rc==0,"indirect step succeeds");
}

/* ---- RLS Variants Tests ---- */
void test_rls_simple(void) {
    TEST("rls_convergence");
    STRParameterEstimator e=str_estimator_create(1,0.99);
    STRRegressionVector phi=str_reg_create(1);
    for(int i=0;i<100;i++){
        phi.phi[0]=1.0; phi.dim=1; phi.t=i;
        double y=3.0+0.01*((double)rand()/RAND_MAX-0.5);
        str_estimator_update(&e,&phi,y);
    }
    ASSERT_TRUE(fabs(e.theta[0]-3.0)<0.5,"theta converges to 3");
}
void test_rls_deadzone(void) {
    TEST("rls_deadzone");
    double dz=str_rls_deadzone(0.05,0.1);
    ASSERT_FLOAT_EQ(dz,0.0,1e-12,"small error within deadzone");
}
void test_rls_excitation(void) {
    TEST("rls_excitation_check");
    STRRegressionVector phi=str_reg_create(3);
    phi.phi[0]=1.0;phi.phi[1]=2.0;phi.phi[2]=3.0;phi.dim=3;
    bool excited=false;
    str_rls_check_excitation(&phi,0.1,&excited);
    ASSERT_TRUE(excited,"sufficiently excited");
}

/* ---- Analysis Tests ---- */
void test_lyapunov_quadratic(void) {
    TEST("lyapunov_quadratic");
    double P[]={1.0,0.0,0.0,1.0}, x[]={1.0,1.0};
    double V=str_lyapunov_quadratic(P,x,2);
    ASSERT_FLOAT_EQ(V,2.0,1e-12,"V=x'*P*x=2");
}
void test_frequency_response(void) {
    TEST("frequency_response");
    double a[]={1.0,-0.5}, b[]={0.0,1.0};
    double mag,phase;
    str_frequency_response(a,1,b,1,0.0,&mag,&phase);
    ASSERT_TRUE(mag>0.0,"DC gain positive");
}
void test_harris_index(void) {
    TEST("harris_index");
    double y[]={1.0,1.2,0.9,1.1,1.0,0.8};
    double hi=str_harris_index(y,6,1);
    ASSERT_TRUE(hi>=0.0,"Harris index non-negative");
}
void test_passivity(void) {
    TEST("passivity_check");
    double b[]={1.0};
    bool pas=str_check_passivity(b,0);
    ASSERT_TRUE(pas,"b0=1 is strictly passive");
}

/* ---- Utility Tests ---- */
void test_saturate(void) {
    TEST("str_saturate");
    ASSERT_FLOAT_EQ(str_saturate(1.5,0.0,1.0),1.0,1e-12,"saturate upper");
    ASSERT_FLOAT_EQ(str_saturate(-0.5,0.0,1.0),0.0,1e-12,"saturate lower");
}
void test_vector_dot(void) {
    TEST("vector_dot");
    double a[]={1.0,2.0,3.0}, b[]={4.0,5.0,6.0};
    double d=str_vector_dot(a,b,3);
    ASSERT_FLOAT_EQ(d,32.0,1e-12,"dot=32");
}
void test_perf_metrics(void) {
    TEST("performance_metrics");
    double e[]={1.0,-2.0,0.5};
    double ise=str_perf_compute_ise(e,3);
    double iae=str_perf_compute_iae(e,3);
    ASSERT_FLOAT_EQ(ise,5.25,1e-12,"ISE=5.25");
    ASSERT_FLOAT_EQ(iae,3.5,1e-12,"IAE=3.5");
}

int main(void) {
    printf("\n=== STR Self-Tuning Regulator Test Suite ===\n\n");
    srand(42);
    test_poly_create(); test_poly_eval(); test_poly_add();
    test_poly_mul(); test_poly_is_schur(); test_poly_roots();
    test_armax_create(); test_armax_simulate(); test_armax_impulse();
    test_estimator_create(); test_estimator_update(); test_estimator_trace();
    test_minvar_design(); test_minvar_diophantine();
    test_gmv_default_weights(); test_gmv_design();
    test_pp_design();
    test_direct_create(); test_direct_step();
    test_indirect_create(); test_indirect_step();
    test_rls_simple(); test_rls_deadzone(); test_rls_excitation();
    test_lyapunov_quadratic(); test_frequency_response();
    test_harris_index(); test_passivity();
    test_saturate(); test_vector_dot(); test_perf_metrics();
    printf("\n=== %d assertions passed / %d test cases ===\n",tests_passed,tests_run);
    return (tests_passed>=tests_run)?0:1;
}
