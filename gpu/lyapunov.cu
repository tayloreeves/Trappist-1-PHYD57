// Finite-time two-trajectory Lyapunov estimate for planar TRAPPIST-1.
// Uses the existing initializer, integrator and exploratory checker unchanged.
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <cstdlib>
#include <cmath>
#include <sys/time.h>
#ifndef ENSEMBLE_CPU_ONLY
#include <cuda_runtime.h>
#endif
#include "ensemble_core.hpp"
#include "jacobi_ic.hpp"
using namespace std;

const int S = N*D;
// Fixed dimensionless phase-space norm: star-relative positions and velocities.
const double L0 = 0.04; // AU
const double V0 = 10.0; // AU/yr
struct ChaosResult {
    double growth_log, min_hill, elapsed_yr, initial_delta, endpoint_energy_error;
    int intervals, base_code, shadow_code, valid, complete;
    unsigned int flags;
};

HD inline bool finite_state(const double *x, const double *v) {
    for(int k=0;k<S;++k)
        if(!(fabs(x[k])<1e100 && fabs(v[k])<1e100)) return false;
    return true;
}
HD inline double separation(const double *x,const double *v,const double *y,const double *u) {
    double sum=0.0;
    for(int i=1;i<N;++i) for(int k=0;k<D;++k) {
        int j=D*i+k;
        double dr=((y[j]-x[j])-(y[k]-x[k]))/L0;
        double dv=((u[j]-v[j])-(u[k]-v[k]))/V0;
        sum += dr*dr+dv*dv;
    }
    return sqrt(sum);
}
// Rescale the shadow displacement and remove relative COM/momentum offsets.
HD inline void rescale(const double *x,const double *v,double *y,double *u,
                       const double *m,double factor) {
    double mx[D]={},mv[D]={},mass=0.0;
    for(int i=0;i<N;++i) {
        mass+=m[i];
        for(int k=0;k<D;++k) {
            int j=D*i+k;
            mx[k]+=m[i]*(y[j]-x[j]); mv[k]+=m[i]*(u[j]-v[j]);
        }
    }
    for(int i=0;i<N;++i) for(int k=0;k<D;++k) {
        int j=D*i+k;
        y[j]=x[j]+factor*((y[j]-x[j])-mx[k]/mass);
        u[j]=v[j]+factor*((u[j]-v[j])-mv[k]/mass);
    }
}
HD inline ChaosResult chaos_run(const double *x0,const double *v0,const double *m,
                       const double *R,int steps,double dt,int interval,double eps) {
    ChaosResult r={0.0,1e300,0.0,0.0,0.0,0,STABLE,STABLE,1,0,0u};
    double x[S],v[S],y[S],u[S],w[S];
    for(int k=0;k<S;++k) {x[k]=y[k]=x0[k]; v[k]=u[k]=v0[k];}
    // One reproducible planar perturbation: planet g's Cartesian x coordinate.
    y[D*6]+=eps*L0;
    double delta=separation(x,v,y,u);
    if(!(delta>0 && delta<1e100)) {r.valid=0;return r;}
    rescale(x,v,y,u,m,eps/delta);
    delta=separation(x,v,y,u); r.initial_delta=delta;
    if(!(delta>0 && delta<1e100)) {r.valid=0;return r;}
    const double E0=energy(N,x,v,m);
    StabLimits L=stab_setup(x,v,m,R,D,gg);
    // Both trajectories use the same operational boundaries as the reference.
    for(int t=0;t<=steps;++t) {
        if(!finite_state(x,v) || !finite_state(y,u)) {r.valid=0;break;}
        r.elapsed_yr=t*dt;
        StabExplore a=stab_check_exploratory(x,v,m,L);
        if(a.code!=STABLE) terminal_min_hill(x,L,a);
        else r.flags |= a.flags;
        if(a.min_sep_hill<r.min_hill) r.min_hill=a.min_sep_hill;
        StabExplore b=stab_check_exploratory(y,u,m,L);
        r.base_code=a.code; r.shadow_code=b.code;
        if(a.code!=STABLE || b.code!=STABLE) break;
        if(t>0 && (t%interval==0 || t==steps)) {
            double d=separation(x,v,y,u);
            if(!(d>0 && d<1e100)) {r.valid=0;break;}
            r.growth_log+=log(d/delta); ++r.intervals;
            if(t==steps) {r.complete=1;break;}
            rescale(x,v,y,u,m,eps/d);
            delta=separation(x,v,y,u);
            if(!(delta>0 && delta<1e100)) {r.valid=0;break;}
        }
        if(t<steps) {
            fr4_step(N,x,v,m,dt,w);
            fr4_step(N,y,u,m,dt,w);
        }
    }
    r.endpoint_energy_error=fabs((energy(N,x,v,m)-E0)/E0);
    if(!(r.endpoint_energy_error>=0 && r.endpoint_energy_error<1e100 &&
         fabs(r.growth_log)<1e100 && r.min_hill>=0 && r.min_hill<1e300)) r.valid=0;
    if(!r.valid) r.complete=0;
    return r;
}

#ifndef ENSEMBLE_CPU_ONLY
void check(cudaError_t e) {if(e!=cudaSuccess){cerr<<cudaGetErrorString(e)<<endl;exit(1);}}
__global__ void chaos_kernel(const double *x,const double *v,const double *m,const double *R,
        ChaosResult *out,int count,int steps,double dt,int interval,double eps) {
    int s=blockIdx.x*blockDim.x+threadIdx.x;
    if(s<count) out[s]=chaos_run(x+s*S,v+s*S,m+s*N,R,steps,dt,interval,eps);
}
#endif

double now(){timeval t;gettimeofday(&t,0);return t.tv_sec+1e-6*t.tv_usec;}
bool load(const char *path,int limit,vector<double>& x,vector<double>& v,vector<double>& m) {
    ifstream f(path); string line;
    const char *names[5]={"mass_ratio","period_days","transit_day","ecosw","esinw"};
    stringstream header;header<<"sample_id";
    for(int i=0;i<7;++i)for(int j=0;j<5;++j)header<<','<<char('b'+i)<<'_'<<names[j];
    if(!getline(f,line))return false;
    if(!line.empty()&&line[line.size()-1]=='\r')line.resize(line.size()-1);
    if(line!=header.str())return false;
    int s=0;
    while((limit==0||s<limit)&&getline(f,line)) {
        for(unsigned j=0;j<line.size();++j)if(line[j]==',')line[j]=' ';
        istringstream row(line);int id;JacobiPlanet p[7];
        if(!(row>>id)||id!=s)return false;
        for(int i=0;i<7;++i)if(!(row>>p[i].mass_ratio>>p[i].period_days>>p[i].transit_day>>p[i].ecosw>>p[i].esinw))return false;
        string extra;if(row>>extra)return false;
        double xx[S],vv[S],mm[N];
        if(jacobi_initial_state(p,0.0898,7257.93115525,xx,vv,mm))return false;
        x.insert(x.end(),xx,xx+S);v.insert(v.end(),vv,vv+S);m.insert(m.end(),mm,mm+N);++s;
    }
    return s>0&&(limit==0||s==limit);
}
int main(int argc,char**argv) {
    if(argc!=7&&argc!=8){cerr<<"Usage: lyapunov INPUT.csv STEPS DT_YR RENORM_STEPS EPS OUTPUT.csv [FIRST_N]\n";return 1;}
    char *end;long ns=strtol(argv[2],&end,10);if(*end||ns<1||ns>1000000000L)return 1;
    double dt=strtod(argv[3],&end);if(*end||!(dt>0&&dt<1))return 1;
    long ni=strtol(argv[4],&end,10);if(*end||ni<1||ni>ns)return 1;
    double eps=strtod(argv[5],&end);if(*end||!(eps>=1e-12&&eps<=1e-3))return 1;
    long limit=0;if(argc==8){limit=strtol(argv[7],&end,10);if(*end||limit<1||limit>1000000L)return 1;}
    if(string(argv[1])==string(argv[6]))return 1;
    vector<double>x,v,m;if(!load(argv[1],(int)limit,x,v,m)){cerr<<"Invalid input CSV\n";return 1;}
    int count=(int)(m.size()/N);vector<ChaosResult> out(count);
    double R[N];const double RE[7]={1.116,1.097,0.788,0.920,1.045,1.129,0.755};
    R[0]=0.1192*0.00465047;for(int i=1;i<N;++i)R[i]=RE[i-1]*4.26352e-5;
    cout<<"Systems: "<<count<<" | Horizon (yr): "<<ns*dt<<" | dt: "<<dt<<" | Renorm interval (yr): "<<ni*dt<<" | Epsilon: "<<eps<<endl;
    double start=now();
#ifdef ENSEMBLE_CPU_ONLY
    for(int s=0;s<count;++s)out[s]=chaos_run(&x[s*S],&v[s*S],&m[s*N],R,(int)ns,dt,(int)ni,eps);
#else
    double *dx,*dv,*dm,*dR;ChaosResult *dr;
    check(cudaMalloc(&dx,x.size()*sizeof(double)));check(cudaMalloc(&dv,v.size()*sizeof(double)));
    check(cudaMalloc(&dm,m.size()*sizeof(double)));check(cudaMalloc(&dR,sizeof(R)));check(cudaMalloc(&dr,out.size()*sizeof(ChaosResult)));
    check(cudaMemcpy(dx,x.data(),x.size()*sizeof(double),cudaMemcpyHostToDevice));
    check(cudaMemcpy(dv,v.data(),v.size()*sizeof(double),cudaMemcpyHostToDevice));
    check(cudaMemcpy(dm,m.data(),m.size()*sizeof(double),cudaMemcpyHostToDevice));
    check(cudaMemcpy(dR,R,sizeof(R),cudaMemcpyHostToDevice));
    start=now();
    chaos_kernel<<<(count+31)/32,32>>>(dx,dv,dm,dR,dr,count,(int)ns,dt,(int)ni,eps);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    check(cudaMemcpy(out.data(),dr,out.size()*sizeof(ChaosResult),cudaMemcpyDeviceToHost));
    check(cudaFree(dx));check(cudaFree(dv));check(cudaFree(dm));check(cudaFree(dR));check(cudaFree(dr));
#endif
    double elapsed=now()-start;
    ofstream f(argv[6]);if(!f){cerr<<"Cannot write output\n";return 1;}
    f<<setprecision(17)<<"sample_id,ftle_per_yr,log_growth,intervals,elapsed_yr,complete,numerical_valid,base_code,shadow_code,flags,min_sep_hill,endpoint_energy_error,initial_delta,dt_yr,renorm_steps,epsilon,horizon_yr\n";
    int complete=0,invalid=0;double lo=1e300,hi=-1e300;
    for(int s=0;s<count;++s){const ChaosResult&r=out[s];f<<s<<',';
        if(r.complete&&r.valid){double a=r.growth_log/r.elapsed_yr;f<<a;lo=fmin(lo,a);hi=fmax(hi,a);++complete;}
        if(!r.valid)++invalid;
        f<<','<<r.growth_log<<','<<r.intervals<<','<<r.elapsed_yr<<','<<r.complete<<','<<r.valid<<','<<r.base_code<<','<<r.shadow_code<<','<<r.flags<<','<<r.min_hill<<','<<r.endpoint_energy_error<<','<<r.initial_delta<<','<<dt<<','<<ni<<','<<eps<<','<<ns*dt<<'\n';
    }
    f.close();if(!f)return 1;
    cout<<"Wall time (s): "<<elapsed<<"\nComplete FTLE estimates: "<<complete<<'/'<<count<<" | Numerical failures: "<<invalid<<'\n';
    if(complete)cout<<"FTLE range (1/yr): "<<lo<<" to "<<hi<<'\n';
    cout<<"Output: "<<argv[6]<<endl;
    return invalid?2:0;
}
