#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#ifndef ENSEMBLE_CPU_ONLY
#include <cuda_runtime.h>
#endif
#include "ensemble_core.hpp"
#include "monte_carlo.hpp"
using namespace std;

const int K = 32;              // Short integration pilot
const int SAMPLES = 4096;      // Sampling validation, not integration count
const int P = 35;

void flatten(const JacobiPlanet *p, double *z)
{
    for (int i=0; i<7; ++i)
    {
        z[5*i]=p[i].mass_ratio; z[5*i+1]=p[i].period_days;
        z[5*i+2]=p[i].transit_day; z[5*i+3]=p[i].ecosw;
        z[5*i+4]=p[i].esinw;
    }
}

#ifndef ENSEMBLE_CPU_ONLY
void check(cudaError_t err)
{
    if (err != cudaSuccess) { cerr << cudaGetErrorString(err) << endl; exit(1); }
}
__global__ void simulate_mc(double *x, double *v, const double *m,
                            const double *R, RunResult *result, int steps, double dt)
{
    int s=blockIdx.x*blockDim.x+threadIdx.x;
    if (s<K) result[s]=run_system(x+s*N*D,v+s*N*D,m+s*N,R,steps,dt);
}
#endif

int main()
{
    const unsigned seed=572026;
    const int steps=100;
    const double dt=0.00001;
    srand(seed);
    double x[K*N*D], v[K*N*D], m[K*N], R[N];
    const double RE[7]={1.116,1.097,0.788,0.920,1.045,1.129,0.755};
    R[0]=0.1192*0.00465047;
    for (int i=1;i<N;++i) R[i]=RE[i-1]*4.26352e-5;

    JacobiPlanet mean[7],sigma[7],p[7];
    nominal_jacobi_parameters(mean); gaussian_sigmas(sigma);
    double mu[P],sd[P],sum[P]={},cross[P][P]={};
    flatten(mean,mu); flatten(sigma,sd);
    ofstream samples("mc_gaussian_samples.csv");
    if (!samples) return 1;
    samples << setprecision(17) << "sample_id";
    const char *names[5]={"mass_ratio","period_days","transit_day","ecosw","esinw"};
    for (int i=0;i<7;++i) for (int j=0;j<5;++j) samples<<','<<char('b'+i)<<'_'<<names[j];
    samples<<'\n';
    int rejected=0;
    for (int s=0;s<SAMPLES;++s)
    {
        double xx[N*D],vv[N*D],mm[N],z[P];
        int tries=0;
        do {
            if (++tries>1000) { cerr<<"Too many rejected draws\n"; return 1; }
            sample_gaussian(p);
            if (!jacobi_initial_state(p,0.0898,7257.93115525,xx,vv,mm)) break;
            ++rejected;
        } while (true);
        flatten(p,z); samples<<s;
        for (int j=0;j<P;++j) { samples<<','<<z[j]; z[j]=(z[j]-mu[j])/sd[j]; sum[j]+=z[j]; }
        samples<<'\n';
        for (int i=0;i<P;++i) for (int j=0;j<P;++j) cross[i][j]+=z[i]*z[j];
        if (s<K) {
            for(int j=0;j<N*D;++j) { x[s*N*D+j]=xx[j]; v[s*N*D+j]=vv[j]; }
            for(int j=0;j<N;++j) m[s*N+j]=mm[j];
        }
    }
    samples.close();
    double cov[P][P],maxMean=0,maxSd=0,maxCorr=0;
    for(int i=0;i<P;++i) for(int j=0;j<P;++j)
        cov[i][j]=(cross[i][j]-sum[i]*sum[j]/SAMPLES)/(SAMPLES-1);
    for(int i=0;i<P;++i) {
        maxMean=fmax(maxMean,fabs(sum[i]/SAMPLES));
        maxSd=fmax(maxSd,fabs(sqrt(cov[i][i])-1));
        for(int j=0;j<i;++j) maxCorr=fmax(maxCorr,fabs(cov[i][j]/sqrt(cov[i][i]*cov[j][j])));
    }
    cout<<"Seed: "<<seed<<" | Valid samples: "<<SAMPLES<<" | Rejected: "<<rejected<<endl;
    cout<<"Max standardized mean error: "<<maxMean<<"\nMax standardized SD error: "<<maxSd
        <<"\nMax absolute off-diagonal correlation: "<<maxCorr<<endl;
    double xc[K*N*D],vc[K*N*D]; RunResult cpu[K];
    for(int i=0;i<K*N*D;++i) { xc[i]=x[i]; vc[i]=v[i]; }
    for(int s=0;s<K;++s) cpu[s]=run_system(xc+s*N*D,vc+s*N*D,m+s*N,R,steps,dt);
    bool passed=true;
    for(int i=0;i<K*N*D;++i) if (!(fabs(xc[i])<1e100 && fabs(vc[i])<1e100)) passed=false;
    RunResult *out=cpu;
#ifndef ENSEMBLE_CPU_ONLY
    double *dx,*dv,*dm,*dR; RunResult *dr, gpu[K];
    check(cudaMalloc(&dx,sizeof(x))); check(cudaMalloc(&dv,sizeof(v)));
    check(cudaMalloc(&dm,sizeof(m))); check(cudaMalloc(&dR,sizeof(R))); check(cudaMalloc(&dr,sizeof(gpu)));
    check(cudaMemcpy(dx,x,sizeof(x),cudaMemcpyHostToDevice)); check(cudaMemcpy(dv,v,sizeof(v),cudaMemcpyHostToDevice));
    check(cudaMemcpy(dm,m,sizeof(m),cudaMemcpyHostToDevice)); check(cudaMemcpy(dR,R,sizeof(R),cudaMemcpyHostToDevice));
    simulate_mc<<<(K+31)/32,32>>>(dx,dv,dm,dR,dr,steps,dt);
    check(cudaGetLastError()); check(cudaDeviceSynchronize());
    check(cudaMemcpy(x,dx,sizeof(x),cudaMemcpyDeviceToHost)); check(cudaMemcpy(v,dv,sizeof(v),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(gpu,dr,sizeof(gpu),cudaMemcpyDeviceToHost));
    double maxX=0,maxV=0;
    for(int i=0;i<K*N*D;++i) {
        double ex=fabs(x[i]-xc[i]), ev=fabs(v[i]-vc[i]);
        if (!(ex<=1e-10 && ev<=1e-10)) passed=false;
        maxX=fmax(maxX,ex); maxV=fmax(maxV,ev);
    }
    for(int s=0;s<K;++s) if (!same_run(cpu[s],gpu[s])) passed=false;
    cout<<"Maximum position difference: "<<maxX<<"\nMaximum velocity difference: "<<maxV<<endl;
    check(cudaFree(dx)); check(cudaFree(dv)); check(cudaFree(dm)); check(cudaFree(dR)); check(cudaFree(dr));
    out=gpu;
#endif
    ofstream results("mc_gaussian_pilot.csv");
    if (!results) return 1;
    results<<setprecision(17)<<"sample_id,event_code,stop_step,observed_time_yr,censored,body_i,body_j,hill_flags,encounter_flags,infall_flags,flags,min_sep_hill,min_hill_step,min_hill_i,min_hill_j\n";
    int survivors=0;
    for(int s=0;s<K;++s) {
        RunResult r=out[s]; bool censored=r.stop_step==-1;
        if(censored) ++survivors;
        results<<s<<','<<r.event.code<<','<<r.stop_step<<','<<(censored?steps:r.stop_step)*dt<<','<<censored<<','
               <<r.event.i<<','<<r.event.j<<','<<r.event.hill_flags<<','
               <<r.event.encounter_flags<<','<<r.event.infall_flags<<','<<r.event.flags<<','
               <<r.event.min_sep_hill<<','<<r.min_hill_step<<','<<r.event.min_i<<','<<r.event.min_j<<'\n';
        if (!(r.event.min_sep_hill>=0.0 && r.event.min_sep_hill<1e300 && r.min_hill_step>=0)) passed=false;
    }
    cout<<"Pilot survivors: "<<survivors<<"/"<<K<<" | Horizon (years): "<<steps*dt<<endl;
    cout<<"Pilot passed: "<<passed<<endl;
    return passed?0:1;
}
