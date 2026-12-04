// Scientific run of the validated Gaussian population; no new random draws.
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <sys/time.h>
#ifndef ENSEMBLE_CPU_ONLY
#include <cuda_runtime.h>
#endif
#include "ensemble_core.hpp"
#include "jacobi_ic.hpp"
using namespace std;

const int K = 4096;
static double x[K*N*D], v[K*N*D], m[K*N], R[N];
static double E0[K], hill0[K];
static RunResult result[K];

// Wall-clock timing (seconds).
double now() {
    timeval t; gettimeofday(&t, 0);
    return t.tv_sec + 1e-6*t.tv_usec;
}

bool load_samples(const char *path) {
    ifstream f(path);
    string line;
    const char *names[5]={"mass_ratio","period_days","transit_day","ecosw","esinw"};
    stringstream header; header << "sample_id";
    for(int i=0;i<7;++i) for(int j=0;j<5;++j) header << ',' << char('b'+i) << '_' << names[j];
    if (!getline(f,line)) return false;
    if (!line.empty() && line[line.size()-1]=='\r') line.resize(line.size()-1);
    if (line != header.str()) { cerr << "Unexpected CSV header\n"; return false; }
    for(int s=0;s<K;++s) {
        if (!getline(f,line)) return false;
        for(unsigned j=0;j<line.size();++j) if(line[j]==',') line[j]=' ';
        istringstream row(line);
        int id; JacobiPlanet p[7];
        if (!(row>>id) || id!=s) return false;
        for(int i=0;i<7;++i) {
            if (!(row>>p[i].mass_ratio>>p[i].period_days>>p[i].transit_day>>p[i].ecosw>>p[i].esinw)) return false;
        }
        string extra; if(row>>extra) return false;
        double *xs=x+s*N*D, *vs=v+s*N*D, *ms=m+s*N;
        if(jacobi_initial_state(p,0.0898,7257.93115525,xs,vs,ms)) return false;
        E0[s]=energy(N,xs,vs,ms);
        StabLimits L=stab_setup(xs,vs,ms,R,D,gg);
        StabExplore r=stab_check_exploratory(xs,vs,ms,L);
        if(r.code!=STABLE) terminal_min_hill(xs,L,r);
        hill0[s]=r.min_sep_hill;
    }
    while(getline(f,line)) if(line.find_first_not_of(" \t\r")!=string::npos) return false;
    return true;
}

#ifndef ENSEMBLE_CPU_ONLY
void check(cudaError_t e) {
    if(e!=cudaSuccess) { cerr << cudaGetErrorString(e) << endl; exit(1); }
}
__global__ void full_kernel(double *x,double *v,const double *m,const double *R,
                            RunResult *out,int steps,double dt) {
    int s=blockIdx.x*blockDim.x+threadIdx.x;
    if(s<K) out[s]=run_system(x+s*N*D,v+s*N*D,m+s*N,R,steps,dt);
}
#endif

int main(int argc,char **argv) {
    if(argc!=5) {
        cerr << "Usage: gaussian_full INPUT.csv STEPS DT_YEARS OUTPUT.csv\n";
        return 1;
    }
    char *end;
    long ns=strtol(argv[2],&end,10);
    if(*end || ns<1 || ns>1000000000L) { cerr<<"Invalid step count\n"; return 1; }
    const int steps=(int)ns;
    const double dt=strtod(argv[3],&end);
    if(*end || !(dt>0 && dt<1.0)) { cerr<<"Invalid timestep\n"; return 1; }
    if(string(argv[1])==string(argv[4])) { cerr<<"Use separate input and output paths\n"; return 1; }
    const double RE[7]={1.116,1.097,0.788,0.920,1.045,1.129,0.755};
    R[0]=0.1192*0.00465047;
    for(int i=1;i<N;++i) R[i]=RE[i-1]*4.26352e-5;
    if(!load_samples(argv[1])) { cerr<<"Invalid sample CSV or initialization failure\n"; return 1; }
    cout<<"Systems: "<<K<<" | Steps: "<<steps<<" | dt (yr): "<<dt
        <<" | Horizon (yr): "<<steps*dt<<endl;
    double elapsed;
#ifdef ENSEMBLE_CPU_ONLY
    double start=now();
    for(int s=0;s<K;++s) result[s]=run_system(x+s*N*D,v+s*N*D,m+s*N,R,steps,dt);
    elapsed=now()-start;
#else
    double *dx,*dv,*dm,*dR; RunResult *dr;
    check(cudaMalloc(&dx,sizeof(x))); check(cudaMalloc(&dv,sizeof(v)));
    check(cudaMalloc(&dm,sizeof(m))); check(cudaMalloc(&dR,sizeof(R)));
    check(cudaMalloc(&dr,sizeof(result)));
    check(cudaMemcpy(dx,x,sizeof(x),cudaMemcpyHostToDevice));
    check(cudaMemcpy(dv,v,sizeof(v),cudaMemcpyHostToDevice));
    check(cudaMemcpy(dm,m,sizeof(m),cudaMemcpyHostToDevice));
    check(cudaMemcpy(dR,R,sizeof(R),cudaMemcpyHostToDevice));
    double start=now();
    full_kernel<<<(K+31)/32,32>>>(dx,dv,dm,dR,dr,steps,dt);
    check(cudaGetLastError()); check(cudaDeviceSynchronize());
    elapsed=now()-start;
    check(cudaMemcpy(x,dx,sizeof(x),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(v,dv,sizeof(v),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(result,dr,sizeof(result),cudaMemcpyDeviceToHost));
    check(cudaFree(dx)); check(cudaFree(dv)); check(cudaFree(dm));
    check(cudaFree(dR)); check(cudaFree(dr));
#endif
    ofstream f(argv[4]); if(!f) { cerr<<"Cannot open output CSV\n"; return 1; }
    f<<setprecision(17)<<"sample_id,event_code,stop_step,observed_time_yr,censored,body_i,body_j,hill_flags,encounter_flags,infall_flags,flags,min_sep_hill,min_hill_step,min_hill_i,min_hill_j,initial_sep_hill,relative_energy_error,numerical_valid,dt_yr,horizon_yr\n";
    int survivors=0, invalid=0, flagged=0, counts[6]={};
    double maximum_error=0, smallest=1e300;
    for(int s=0;s<K;++s) {
        const RunResult &r=result[s];
        const StabExplore &a=r.event;
        bool valid=(a.code>=STABLE && a.code<=INFALL && r.stop_step>=-1 && r.stop_step<=steps &&
                    ((r.stop_step==-1)==(a.code==STABLE)) &&
                    a.min_sep_hill>=0 && a.min_sep_hill<1e300 && r.min_hill_step>=0);
        for(int j=0;j<N*D;++j) if(!(fabs(x[s*N*D+j])<1e100 && fabs(v[s*N*D+j])<1e100)) valid=false;
        double err=fabs((energy(N,x+s*N*D,v+s*N*D,m+s*N)-E0[s])/E0[s]);
        if(!(err>=0 && err<1e100)) valid=false;
        bool censored=valid && r.stop_step==-1;
        if(valid) {
            ++counts[a.code]; if(censored) ++survivors;
            if(a.flags) ++flagged;
            maximum_error=fmax(maximum_error,err); smallest=fmin(smallest,a.min_sep_hill);
        } else ++invalid;
        f<<s<<','<<a.code<<','<<r.stop_step<<',';
        if(valid) f<<(censored?steps:r.stop_step)*dt;
        f<<','<<censored<<','<<a.i<<','<<a.j<<','<<a.hill_flags<<','<<a.encounter_flags<<','
         <<a.infall_flags<<','<<a.flags<<','<<a.min_sep_hill<<','<<r.min_hill_step<<','
         <<a.min_i<<','<<a.min_j<<','<<hill0[s]<<','<<err<<','<<valid<<','<<dt<<','<<steps*dt<<'\n';
    }
    f.close(); if(!f) { cerr<<"CSV write failed\n"; return 1; }
    cout<<"Integration wall time (s): "<<elapsed<<"\nSurvivors: "<<survivors<<"/"<<K
        <<" | Flagged: "<<flagged<<" | Numerical failures: "<<invalid<<endl;
    for(int c=1;c<=INFALL;++c) cout<<stab_name(c)<<": "<<counts[c]<<'\n';
    cout<<"Smallest Hill separation: "<<smallest<<"\nMax endpoint relative energy error: "<<maximum_error
        <<"\nOutput: "<<argv[4]<<endl;
    return invalid?2:0;
}
