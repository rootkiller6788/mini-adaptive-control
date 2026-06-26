#include "str_core.h"
#include "str_gmv.h"
#include "str_minvar.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
int main(void) {
    printf("=== Example 2: Generalized Minimum Variance STR ===\n\n");
    printf("Clarke-Gawthrop (1979): min E{[P*y(t+d)-R*yr]^2 + [Q'*u]^2}\n\n");
    double a[]={1.0,-0.8}, b[]={0.0,0.2,0.1}, c[]={1.0};
    STRARMAXModel plant=str_armax_create(1,2,0,1,a,b,c);
    printf("Plant: A=1-0.8z^-1, B=0.2z^-1+0.1z^-2, d=1\n");
    STRGMVWeights w=str_gmv_default_weights(1,2);
    w.P.coeff[0]=1.0;w.P.degree=0;
    w.R_w.coeff[0]=1.0;w.R_w.degree=0;
    w.Q_prime.coeff[0]=0.1;w.Q_prime.degree=0;
    printf("Weights: P=1, R=1, Q'=0.1\n");
    STRGMVController gmv=str_gmv_design(&plant,&w);
    printf("GMV design: %s\n",gmv.is_valid?"VALID":"INVALID");
    STRMinimumVariance mv=str_minvar_design(&plant);
    printf("MV (for comparison): %s\n",mv.is_design_valid?"VALID":"INVALID");
    int N=80;
    double yh[200],uh[200],yref[200];
    memset(yh,0,sizeof(yh));memset(uh,0,sizeof(uh));
    for(int t=0;t<N;t++) yref[t]=(t>=20)?1.0:0.0;
    STRSelfTuningRegulator str=str_create(1,2,0,1,2,true,0.1,0.98);
    str_set_control_limits(&str,-3.0,3.0);
    STRPerformance perf=str_perf_create();
    printf("\nStep |  y(t)    |  u(t)    |  yref |  cost\n");
    for(int t=0;t<N;t++){
        double nz=0.005*((double)rand()/RAND_MAX-0.5);
        yh[t]=str_armax_simulate(&plant,uh,nz,t,yh);
        STRRegressionVector phi=str_reg_create(4);
        phi.phi[0]=-yh[t-1];phi.phi[1]=uh[t-1];phi.phi[2]=uh[t-2];
        phi.phi[3]=0.0;phi.dim=4;
        str_estimator_update(&str.estimator,&phi,yh[t]);
        str.model.a[1]=-str.estimator.theta[0];
        str.model.b[1]=str.estimator.theta[1];str.model.b[2]=str.estimator.theta[2];
        STRGMVController gmv_t=str_gmv_design(&str.model,&w);
        if(gmv_t.is_valid){
            double yr=yref[t],u_cmd,*u_out=&u_cmd;
            STRController ctrl; memset(&ctrl,0,sizeof(ctrl));
            ctrl.y_prev[0]=yh[t];ctrl.yref_prev[0]=yr;
            str_gmv_compute_u(&gmv_t,&ctrl,yr,u_out);
            uh[t]=str_saturate(u_cmd,-3.0,3.0);
        }
        str_perf_update(&perf,yh[t],yref[t],uh[t],t);
        if(t%10==0) printf("%4d | %+.4f  | %+.4f  | %+.1f   | %.4f\n",
            t,yh[t],uh[t],yref[t],perf.ise);
    }
    printf("\nFinal Performance: ISE=%.6f IAE=%.6f\n",perf.ise,perf.iae);
    return 0;
}
