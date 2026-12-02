#include <cstdio>
#include <cmath>
#include <vector>
#include "integrator.hpp"

//number of bodies in the test: sun + earth
constexpr int nb=2;

int main()
{
    const double pi=3.14159265358979323846;

    //masses in msun: sun, earth
    double m[nb]={1.0,3.003e-6};
    double mt=m[0]+m[1];

    //circular two-body orbit of separation r
    //relative speed vr = sqrt(g*mt/r), period p = 2*pi*sqrt(r^3/(g*mt))
    double r=1.0;
    double vr=std::sqrt(gg*mt/r);
    double p=2.0*pi*std::sqrt(r*r*r/(gg*mt));

    //start with the largest timestep, halve it each pass
    double dt0=p/100.0, err[3];

    //test 1: convergence order over one orbit
    std::printf("%-10s %14s %14s %8s\n","dt","pos error","dE/E","order");
    for(int c=0;c<3;c++)
    {
        //dt halves each pass: dt0, dt0/2, dt0/4
        double dt=dt0/(1<<c);
        long   ns=std::lround(p/dt);

        //state arrays and forest-ruth workspace (vector frees itself)
        double x[nd*nb]={0}, v[nd*nb]={0};
        std::vector<double> w(wsize(nb));

        //barycentric start: centre of mass at rest at the origin
        x[0]=-(m[1]/mt)*r;   v[1]=-(m[1]/mt)*vr;
        x[nd]=(m[0]/mt)*r;   v[nd+1]=(m[0]/mt)*vr;
        double xe0=x[nd], ye0=x[nd+1];

        //reference energy before integrating
        double e0=energy(nb,x,v,m);

        //integrate exactly one period
        for(long s=0;s<ns;s++)
        {
            fr4_step(nb,x,v,m,dt,w.data());
        }

        //after one period the earth should be back where it started
        double dx=x[nd]-xe0, dy=x[nd+1]-ye0;
        err[c]=std::sqrt(dx*dx+dy*dy);

        //relative energy change over the run
        double de=std::fabs((energy(nb,x,v,m)-e0)/e0);

        //order = log2(error(dt)/error(dt/2)); forest-ruth should give about 4
        if(c==0)
        {
            std::printf("%-10.5f %14.3e %14.3e %8s\n",dt,err[c],de,"-");
        }
        else
        {
            std::printf("%-10.5f %14.3e %14.3e %8.2f\n",dt,err[c],de,std::log2(err[c-1]/err[c]));
        }
    }

    //test 2: long run, energy error should stay bounded for a symplectic method
    double dt=p/100.0, emax=0.0;
    double x[nd*nb]={0}, v[nd*nb]={0};
    std::vector<double> w(wsize(nb));
    x[0]=-(m[1]/mt)*r;
    v[1]=-(m[1]/mt)*vr;
    x[nd]=(m[0]/mt)*r;
    v[nd+1]=(m[0]/mt)*vr;
    double e0=energy(nb,x,v,m);

    //100000 steps = 1000 orbits, track the largest relative energy error so far
    for(long s=0;s<100000;s++)
    {
        fr4_step(nb,x,v,m,dt,w.data());
        double de=std::fabs((energy(nb,x,v,m)-e0)/e0);
        if(de>emax)
        {
            emax=de;
        }
        if((s+1)%10000==0) 
        {
            std::printf("orbit %6ld  max dE/E so far %10.3e\n",(s+1)/100,emax);
        }
    }
    return 0;
}