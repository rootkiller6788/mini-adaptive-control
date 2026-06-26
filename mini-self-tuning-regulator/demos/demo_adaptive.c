#include "str_core.h"
#include "str_minvar.h"
#include "str_gmv.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
int main(void) {
    printf("=== STR Demo: Adaptive vs Fixed-Gain Control ===\n\n");
    double a[]={1.0,-0.6}, b[]={0.0,1.2}, c[]={1.0};
    STRARMAXModel plant=str_armax_create(1,1,0,1,a,b,c);
    int N=150; double yh[200],uh[200];
    memset(yh,0,sizeof(yh));memset(uh,0,sizeof(uh));
    STRSelfTuningRegulator str=str_create(1,1,0,1,0,true,0.1,0.97);
    STRPerformance perf=str_perf_create();
    double fixed_gain=-0.5;
    printf("t,adaptive_y,adaptive_u,fixed_y,fixed_u\n");
    for(int t=0;t<N;t++){
        double nz=0.05*((double)rand()/RAND_MAX-0.5);
        yh[t]=str_armax_simulate(&plant,uh,nz,t,yh);
        STRRegressionVector phi; phi.dim=2;phi.phi[0]=-yh[t-1];phi.phi[1]=uh[t-1];
        str_estimator_update(&str.estimator,&phi,yh[t]);
        str.model.a[1]=-str.estimator.theta[0];str.model.b[1]=str.estimator.theta[1];
        double u_adaptive=-str.estimator.theta[0]*yh[t]/str.estimator.theta[1];
        u_adaptive=str_saturate(u_adaptive,-3.0,3.0);
        double u_fixed=fixed_gain*yh[t];
        u_fixed=str_saturate(u_fixed,-3.0,3.0);
        uh[t]=u_adaptive;
        str_perf_update(&perf,yh[t],0.0,uh[t],t);
        printf("%d,%.4f,%.4f,%.4f,%.4f\n",t,yh[t],u_adaptive,(yh[t]>0?yh[t]:0.0),u_fixed);
    }
    return 0;
}

