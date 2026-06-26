#include "dac_core.h"
#include "dac_mrac.h"
#include "dac_rls.h"
#include "dac_str.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

#define TP() printf("  PASS: %s\n", __func__)
#define TC(c,m) do{if(!(c)){fprintf(stderr,"FAIL %s:%d: %s\n",__FILE__,__LINE__,m);assert(0);}}while(0)

static int t_ss(void){DACStateSpace*s=dac_ss_create(3,2,2);TC(s,"create");dac_ss_free(s);TP();return 0;}
static int t_poly(void){DACPolynomial p=dac_poly_create(3);p.coeffs[3]=2.0;TC(fabs(dac_poly_eval(&p,1.0)-2.0)<0.001,"eval");dac_poly_free(&p);TP();return 0;}
static int t_tf(void){double n[]={1,0.5},d[]={1,-0.8};DACTransferFunction tf=dac_tf_create(n,1,d,1,2);TC(tf.delay==2,"delay");dac_tf_free(&tf);TP();return 0;}
static int t_ctrl(void){DACAdaptiveController*c=dac_controller_create(6,DAC_STR_DIRECT);TC(c,"create");TC(c->state==DAC_STATE_INIT,"init");dac_controller_free(c);TP();return 0;}
static int t_buf(void){DACRingBuffer*b=dac_buffer_create(5);for(int i=0;i<7;i++)dac_buffer_push(b,(double)i);TC(dac_buffer_get(b,0)>5.0,"last");dac_buffer_free(b);TP();return 0;}
static int t_rls(void){DACParameterEstimate*e=dac_rls_init(3,NULL,1000.0,0.99);double phi[]={1,0.5,0.25};double eps=dac_rls_update(e,phi,14.0);TC(fabs(eps-14.0)<1.0,"pred");dac_rls_free(e);TP();return 0;}
static int t_grad(void){double th[]={0,0},phi[]={1,0};dac_gradient_update(th,2,phi,0.5,0.1,0.01);TC(fabs(th[0]-0.0495)<0.01,"grad");TP();return 0;}
static int t_proj(void){double th[]={0,0},phi[]={1,0};dac_projection_update(th,2,phi,3.0,1.0);TC(fabs(th[0]-3.0)<0.01,"proj");TP();return 0;}
static int t_kalm(void){DACParameterEstimate*e=dac_kalman_init(2,NULL,0.01,1.0);double phi[]={1,1};TC(fabs(dac_kalman_update(e,phi,5.0,0.001,1.0)-5.0)<1.0,"kalm");dac_rls_free(e);TP();return 0;}
static int t_ref(void){DACReferenceModel*r=dac_mrac_ref_create(1.0,0.7,0.1,1.0);TC(r,"ref");dac_mrac_ref_step(r,1.0);TC(fabs(dac_mrac_ref_output(r))<5.0,"out");dac_mrac_ref_free(r);TP();return 0;}
static int t_mit(void){double th[]={0.5,-0.3},om[]={1,0.5},n[]={1},d[]={1};DACTransferFunction tf=dac_tf_create(n,0,d,0,0);double s=dac_mrac_mit_rule(th,2,om,0.2,0.1,0.01,&tf);TC(s>0.0,"mit");dac_tf_free(&tf);TP();return 0;}
static int t_lyap(void){double th[]={0,0},ph[]={1,0},G[]={0.1,0,0,0.1};dac_mrac_lyapunov_update(th,2,ph,0.3,G,0.0);TC(fabs(th[0]+0.03)<0.001,"lyap");TP();return 0;}
static int t_dioph(void){double A[]={1,-1.5,0.7},B[]={1,0.5},Ac[]={1,-0.5,0.2,-0.05};DACDiophantineResult r=dac_diophantine_solve(A,2,B,1,1,Ac,3);TC(r.solvable,"dioph");dac_diophantine_free(&r);TP();return 0;}
static int t_pp(void){double A[]={1,-1.5,0.7},B[]={1,0.5};DACDiophantineResult r=dac_str_pole_placement(A,2,B,1,1,1.0,0.7,0.3,0.1);TC(r.solvable,"pp");dac_diophantine_free(&r);TP();return 0;}
static int t_mv(void){double A[]={1,-0.9},B[]={1,0.2},C[]={1,-0.3};DACDiophantineResult d;bool ok=dac_str_minimum_variance(A,1,B,1,C,1,1,&d);TC(ok,"mv");dac_diophantine_free(&d);TP();return 0;}
static int t_stab(void){double A[]={1,-0.5},B[]={1,0.3},Ac[]={1,-0.2,0.05};DACDiophantineResult d=dac_diophantine_solve(A,1,B,1,1,Ac,2);if(d.solvable)dac_str_closed_loop_stability(&d,A,1,B,1,1);dac_diophantine_free(&d);TP();return 0;}
static int t_pe(void){double a[]={1,0.5},f[]={1,3};TC(fabs(dac_pe_signal(10.0,0.1,a,f,2))<=1.5,"pe");TP();return 0;}
int main(void){printf("=== DAC Tests (17) ===\n");t_ss();t_poly();t_tf();t_ctrl();t_buf();t_rls();t_grad();t_proj();t_kalm();t_ref();t_mit();t_lyap();t_dioph();t_pp();t_mv();t_stab();t_pe();printf("\n=== PASS ===\n");return 0;}
