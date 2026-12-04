#ifndef ENSEMBLE_CORE_HPP
#define ENSEMBLE_CORE_HPP
#include "../cpp/integrator.hpp"
#include "../cpp/kepler_ic.hpp"
#include "../analysis_updated/stability.hpp"
const int N = trappist_n;
const int D = 3;
#if nd != 3
#error Integrator must be compiled in 3D
#endif

struct RunResult
{
    StabExplore event;     // terminal event, cumulative flags, minimum over sampled steps
    int stop_step;
    int min_hill_step;
};

// Terminal checks can return before scanning all 21 pairs. Complete the
// minimum-distance calculation at that step (same instantaneous Hill scale).
HD inline void terminal_min_hill(const double* x, const StabLimits& L,
                                 StabExplore& res)
{
    double rs[N] = {};
    for (int i=1; i<N; ++i)
    {
        double r2=0.0;
        for (int k=0; k<D; ++k) {
            double d=x[D*i+k]-x[k]; r2+=d*d;
        }
        rs[i]=sqrt(r2);
    }
    res.min_sep_hill=1e300;
    res.min_i=res.min_j=-1;
    for (int i=1; i<N; ++i) for (int j=i+1; j<N; ++j)
    {
        double d2=0.0;
        for (int k=0; k<D; ++k) {
            double d=x[D*i+k]-x[D*j+k]; d2+=d*d;
        }
        double rh=L.hill_fac[pair_index(i,j)]*(rs[i]+rs[j]);
        if (!(rh>0.0)) continue;
        double sep=sqrt(d2)/rh;
        if (sep<res.min_sep_hill) {
            res.min_sep_hill=sep; res.min_i=i; res.min_j=j;
        }
    }
}

HD inline RunResult run_system(double* x, double* v,
    const double* m, const double* R, int steps, double dt)
{
    double w[N*D];
    StabLimits L=stab_setup(x,v,m,R,D,gg);
    RunResult result;
    result.stop_step=-1;
    result.min_hill_step=-1;
    unsigned int flags=0u, encounters=0u, hills=0u, infalls=0u;
    double minimum=1e300;
    int min_i=-1, min_j=-1;

    for (int t=0; t<=steps; ++t)
    {
        StabExplore res=stab_check_exploratory(x,v,m,L);
        if (res.code==STABLE)
        {
            // Only complete checks contribute to flag histories. A terminal
            // check can have scanned only part of the system.
            flags |= res.flags;
            encounters |= res.encounter_flags;
            hills |= res.hill_flags;
            infalls |= res.infall_flags;
        }
        else
        {
            terminal_min_hill(x,L,res);
            result.stop_step=t;
        }
        if (res.min_sep_hill<minimum)
        {
            minimum=res.min_sep_hill;
            min_i=res.min_i; min_j=res.min_j;
            result.min_hill_step=t;
        }
        res.flags=flags;
        res.encounter_flags=encounters;
        res.hill_flags=hills;
        res.infall_flags=infalls;
        res.min_sep_hill=minimum;
        res.min_i=min_i; res.min_j=min_j;
        result.event=res;
        if (res.code!=STABLE) return result;
        if (t<steps) fr4_step(N,x,v,m,dt,w);
    }
    return result;
}

// Compare the discrete diagnostics exactly and continuous minimum with a tolerance.
inline bool same_run(const RunResult& a,const RunResult& b)
{
    return a.stop_step==b.stop_step && a.min_hill_step==b.min_hill_step &&
        a.event.code==b.event.code && a.event.i==b.event.i && a.event.j==b.event.j &&
        a.event.flags==b.event.flags && a.event.encounter_flags==b.event.encounter_flags &&
        a.event.hill_flags==b.event.hill_flags && a.event.infall_flags==b.event.infall_flags &&
        a.event.min_i==b.event.min_i && a.event.min_j==b.event.min_j &&
        fabs(a.event.min_sep_hill-b.event.min_sep_hill)<=1e-9;
}
#endif
