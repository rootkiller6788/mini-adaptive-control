#include "str_core.h"
#include "str_pole_place.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
int main(void) {
    printf("=== Example 3: Pole-Placement Self-Tuning Regulator ===\n\n");
    printf("Astrom-Wittenmark (1980): A*R + B*S = Am*Ao\n\n");
    double a[]={1.0,-0.9}, b[]={0.0,0.5}, c[]={1.0};
    STRARMAXModel plant=str_armax_create(1,1,0,1,a,b,c);
    printf("Plant: A=1-0.9z^-1, B=0.5z^-1, d=1\n");
    STRPolePlaceSpec spec; memset(&spec,0,sizeof(spec));
    spec.desired_poles_real[0]=0.6;
    spec.desired_poles_real[1]=0.7;
    spec.n_poles=2;
    spec.observer_poles_real[0]=0.3;
    spec.n_observer_poles=1;
    printf("Desired poles: 0.6, 0.7 (observer: 0.3)\n");
    STRDiophantine dio=str_pole_place_design(&plant,&spec);
    printf("Controller: R degree=%d, S degree=%d, T degree=%d\n",
        dio.R.degree,dio.S.degree,dio.T.degree);
    int N=100;
    double yh[200],uh[200],yref[200];
    memset(yh,0,sizeof(yh));memset(uh,0,sizeof(uh));
    for(int t=0;t<N;t++) yref[t]=(t>=10)?1.0:0.0;
    STRPerformance perf=str_perf_create();
    STRController ctrl; memset(&ctrl,0,sizeof(ctrl));
    printf("\nStep |  y(t)    |  u(t)    |  yref |  sse\n");
    for(int t=0;t<N;t++){
        double nz=0.01*((double)rand()/RAND_MAX-0.5);
        yh[t]=str_armax_simulate(&plant,uh,nz,t,yh);
        str_delay_shift(ctrl.y_prev,STR_MAX_ORDER+1,yh[t]);
        double u_cmd;
        str_pole_place_compute_u(&dio,&ctrl,yref[t],&u_cmd);
        uh[t]=str_saturate(u_cmd,-5.0,5.0);
        str_delay_shift(ctrl.u_prev,STR_MAX_ORDER+1,uh[t]);
        str_perf_update(&perf,yh[t],yref[t],uh[t],t);
        if(t%10==0) printf("%4d | %+.4f  | %+.4f  | %+.1f   | %.4f\n",
            t,yh[t],uh[t],yref[t],yref[t]-yh[t]);
    }
    printf("\nFinal: ISE=%.6f SSE=%.6f Overshoot=%.4f\n",
        perf.ise,perf.steady_state_error,(perf.iae>0?yh[0]:0.0));
    return 0;
}

