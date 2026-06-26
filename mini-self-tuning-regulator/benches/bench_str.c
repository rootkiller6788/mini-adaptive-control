#include "str_core.h"
#include "str_rls.h"
#include "str_minvar.h"
#include <stdio.h>
#include <time.h>
#include <math.h>
int main(void) {
    printf("=== STR Performance Benchmarks ===\n");
    int N=50000;
    STRParameterEstimator e=str_estimator_create(4,0.99);
    STRRegressionVector phi=str_reg_create(4);
    phi.phi[0]=1.0;phi.phi[1]=0.5;phi.phi[2]=-0.3;phi.phi[3]=0.1;phi.dim=4;
    clock_t start=clock();
    for(int i=0;i<N;i++) str_estimator_update(&e,&phi,2.0+0.1*((double)rand()/RAND_MAX));
    clock_t end=clock();
    double ms=1000.0*(end-start)/CLOCKS_PER_SEC;
    printf("RLS update: %d iterations in %.2f ms (%.2f us/iter)\n",N,ms,1000.0*ms/N);
    double a[]={1.0,-0.5},b[]={0.0,1.0},c[]={1.0};
    STRARMAXModel m=str_armax_create(1,1,0,1,a,b,c);
    start=clock();
    for(int i=0;i<10000;i++) str_minvar_design(&m);
    end=clock();
    ms=1000.0*(end-start)/CLOCKS_PER_SEC;
    printf("MV design: 10000 iterations in %.2f ms (%.2f us/iter)\n",ms,1000.0*ms/10000);
    STRPolynomial Ap=str_poly_create(5,(double[]){1.0,-2.1,1.9,-0.8,0.15,-0.01},false);
    double rr[10],ii[10];
    start=clock();
    for(int i=0;i<1000;i++) str_poly_roots(&Ap,rr,ii,5);
    end=clock();
    ms=1000.0*(end-start)/CLOCKS_PER_SEC;
    printf("Root finding: 1000 iterations in %.2f ms\n",ms);
    return 0;
}

