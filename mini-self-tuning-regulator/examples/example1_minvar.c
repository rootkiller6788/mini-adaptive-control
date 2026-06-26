#include "str_core.h"
#include "str_minvar.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
int main(void) {
    printf("=== Example 1: Minimum Variance Self-Tuning Regulator ===\n\n");
    printf("Astrom-Wittenmark (1973): min E{y^2(t+d)}\n\n");
    double a[]={1.0,-0.7}, b[]={0.0,1.0,0.5}, c[]={1.0,0.3};
    STRARMAXModel plant=str_armax_create(1,2,1,1,a,b,c);
    printf("Plant: A(z)=1-0.7z^-1, B(z)=z^-1+0.5z^-2, C(z)=1+0.3z^-1, d=1\n");
    STRMinimumVariance mv=str_minvar_design(&plant);
    printf("MV design: %s\n",mv.is_design_valid?"VALID":"INVALID");
    int N=100, n_params=4;
    STRSelfTuningRegulator str=str_create(1,2,1,1,0,true,0.1,0.98);
    STRPerformance perf=str_perf_create();
    double y_hist[200], u_hist[200];
    memset(y_hist,0,sizeof(y_hist));memset(u_hist,0,sizeof(u_hist));
    printf("\nStep  |     y(t)  |     u(t)  |  theta[0]  |  ISE\n");
    for(int t=0;t<N;t++){
        double noise=0.01*((double)rand()/RAND_MAX-0.5);
        y_hist[t]=str_armax_simulate(&plant,u_hist,noise,t,y_hist);
        STRRegressionVector phi=str_reg_create(n_params);
        phi.phi[0]=-y_hist[t-1];phi.phi[1]=u_hist[t-1];phi.phi[2]=u_hist[t-2];
        phi.phi[3]=0.0;phi.dim=n_params;
        str_estimator_update(&str.estimator,&phi,y_hist[t]);
        str.model.a[1]=-str.estimator.theta[0];
        str.model.b[1]=str.estimator.theta[1];str.model.b[2]=str.estimator.theta[2];
        STRMinimumVariance mv_t=str_minvar_design(&str.model);
        STRController ctrl; memset(&ctrl,0,sizeof(ctrl));
        ctrl.y_prev[0]=y_hist[t];
        double u_cmd=0.0;
        if(mv_t.is_design_valid) str_minvar_compute_u(&mv_t,&ctrl,&u_cmd);
        u_hist[t]=str_saturate(u_cmd,-5.0,5.0);
        str_perf_update(&perf,y_hist[t],0.0,u_hist[t],t);
        if(t%10==0) printf("%4d  | %+.6f | %+.6f | %+.4f   | %.6f\n",
            t,y_hist[t],u_hist[t],str.estimator.theta[0],perf.ise);
    }
    printf("\nFinal: ISE=%.6f IAE=%.6f ITAE=%.6f\n",perf.ise,perf.iae,perf.itae);
    return 0;
}
