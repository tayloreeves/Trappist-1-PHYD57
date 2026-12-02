#ifndef integrator_hpp
#define integrator_hpp

//forest-ruth (4th order symplectic) n-body integrator, c++ version
//units: au, yr, msun  ->  g = 4 pi^2
//state layout: x[nd*i+k] = coordinate k of body i, same for v and a
//nd = 2 for planar, compile with -Dnd=3 for 3d
//nd must be the same for integrator.cpp and every file that includes this header

#ifndef nd
#define nd 2
#endif

#ifndef HD
#ifdef __CUDACC__
#define HD __host__ __device__
#else
#define HD
#endif
#endif

//g in au^3 / (msun yr^2) = 4 pi^2, defined here so integrator.cpp and the tests share one value
#define gg 39.47841760435743

//doubles of scratch needed by fr4_step for n bodies
HD inline int wsize(int n)
{
    return nd*n;
}

//acceleration on every body, newtonian gravity, no softening
//n = number of bodies, x = positions, m = masses, a = output accelerations
HD void accel(int n,const double *x,const double *m,double *a);

//total energy (kinetic + potential), for accuracy checks
HD double energy(int n,const double *x,const double *v,const double *m);

//one forest-ruth step of size dt, advances x and v in place
//w is caller-owned scratch of length wsize(n): one per thread, no allocation inside
HD void fr4_step(int n,double *x,double *v,const double *m,double dt,double *w);

#endif
