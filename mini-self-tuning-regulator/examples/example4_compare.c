#include "str_core.h"
#include "str_direct.h"
#include "str_indirect.h"
#include "str_rls.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
int main(void) {
    printf("=== Example 4: Direct vs Indirect STR Comparison ===\n\n");
    double a[]={1.0,-0.7}, b[]={0.0,1.0}, c[]={1.0};
    STRARMAXModel plant=str_armax_create(1,1,0,1,a,b,c);
    printf("Plant: A=1-0.7z^-1, B=z^-1, d=1\n");
    int N=200;
    double yh_d[300],uh_d[300],yh_i[300],uh_i[300];
    memset(yh_d,0,sizeof(yh_d));memset(uh_d,0,sizeof(uh_d));
    memset(yh_i,0,sizeof(yh_i));memset(uh_i,0,sizeof(uh_i));
    STRDirect dir=str_direct_create(1,1,0,1,DIRECT_MV,0.1,0.98);
    STRIndirect ind=str_indirect_create(1,1,0,1,0,0.1,0.98);
    STRPerformance pd=str_perf_create(),pi=str_perf_create();
    printf("Step | Direct_y | Direct_u | Indirect_y | Indirect_u\n");
    for(int t=0;t<N;t++){
        double nz=0.02*((double)rand()/RAND_MAX-0.5);
        double ud=0.0,ui=0.0;
        yh_d[t]=str_armax_simulate(&plant,uh_d,nz,t,yh_d);
        str_direct_step(&dir,yh_d[t],0.0,&ud); uh_d[t]=ud;
        str_perf_update(&pd,yh_d[t],0.0,ud,t);
        yh_i[t]=str_armax_simulate(&plant,uh_i,nz,t,yh_i);
        str_indirect_step(&ind,yh_i[t],0.0,&ui); uh_i[t]=ui;
        str_perf_update(&pi,yh_i[t],0.0,ui,t);
        if(t%20==0) printf("%4d | %+.4f   | %+.4f   | %+.4f    | %+.4f\n",
            t,yh_d[t],ud,yh_i[t],ui);
    }
    printf("\nDirect:   ISE=%.6f IAE=%.6f\n",pd.ise,pd.iae);
    printf("Indirect: ISE=%.6f IAE=%.6f\n",pi.ise,pi.iae);
    return 0;
}

