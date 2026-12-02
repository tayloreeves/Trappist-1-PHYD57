#include <cmath>
#include "integrator.hpp"

//newtonian gravity and forest-ruth integrator for n bodies in nd dimensions
//a_i = sum_{j!=i} G m_j (x_j-x_i)/|x_j-x_i|^3
HD void accel(int n,const double *x,const double *m,double *a)
{
    //total number of coordinates
    int d=nd*n;

    //initialize acceleration to zero, the loops below only add to it
    for(int i=0;i<d;i++)
    {
        a[i]=0.0;
    }

    for(int i=0;i<n;i++)
    {
        //n(n-1)/2 pairs, each visited once (j>i), no self-interaction
        for(int j=i+1;j<n;j++)
        {
            double dr[nd],r2=0.0;

            //separation vector from i to j and its squared length
            for(int k=0;k<nd;k++)
            {
                dr[k]=x[nd*j+k]-x[nd*i+k];
                r2+=dr[k]*dr[k];
            }

            //f = G/r^3, so f*m*dr is an acceleration of size G*m/r^2 along dr
            double f=gg/(r2*::sqrt(r2));

            //newton's 3rd law: i is pulled toward j with strength m_j,
            //j is pulled toward i with strength m_i (opposite sign)
            for(int k=0;k<nd;k++)
            {
                a[nd*i+k]+=f*m[j]*dr[k];
                a[nd*j+k]-=f*m[i]*dr[k];
            }
        }
    }
}


//total energy = kinetic + potential
//for a symplectic method this oscillates but stays bounded
HD double energy(int n,const double *x,const double *v,const double *m)
{
    //initialize kinetic and potential to zero
    double ek=0.0,ep=0.0;
    for(int i=0;i<n;i++)
    {
        //kinetic energy of body i is 1/2*m*v^2
        double v2=0.0;
        for(int k=0;k<nd;k++)
        {
            v2+=v[nd*i+k]*v[nd*i+k];
        }
        ek+=0.5*m[i]*v2;

        //potential energy of each pair, counted once: -G*m_i*m_j/r
        for(int j=i+1;j<n;j++)
        {
            double r2=0.0;
            for(int k=0;k<nd;k++)
            {
                double q=x[nd*j+k]-x[nd*i+k];
                r2+=q*q;
            }
            ep-=gg*m[i]*m[j]/::sqrt(r2);
        }
    }
    return ek+ep;
}


//one forest-ruth step of size dt, updates x and v in place
//4th order symplectic: alternates drifts (x += c*v*dt) and kicks (v += d*a*dt)
//3 force evaluations per step; w is scratch holding the acceleration (nd*n doubles)
//coefficients use th = 1/(2 - 2^(1/3)):
//  drifts: th/2, (1-th)/2, (1-th)/2, th/2     kicks: th, 1-2*th, th
//the middle kick coefficient is negative, which is normal for this scheme
HD void fr4_step(int n,double *x,double *v,const double *m,double dt,double *w)
{
    int d=nd*n;
    const double th=1.3512071919596578;

    //drift and kick step sizes
    double c1=0.5*th*dt, c2=0.5*(1.0-th)*dt;
    double d1=th*dt,     d2=(1.0-2.0*th)*dt;

    //drift 1, then kick 1 using the acceleration at the new positions
    for(int i=0;i<d;i++)
    {
        x[i]+=c1*v[i];
    }
    accel(n,x,m,w);
    for(int i=0;i<d;i++)
    {
        v[i]+=d1*w[i];
    }

    //drift 2, then kick 2 (negative step)
    for(int i=0;i<d;i++)
    {
        x[i]+=c2*v[i];
    }
    accel(n,x,m,w);
    for(int i=0;i<d;i++)
    {
        v[i]+=d2*w[i];
    }

    //drift 3, then kick 3
    for(int i=0;i<d;i++)
    {
        x[i]+=c2*v[i];
    }
    accel(n,x,m,w);
    for(int i=0;i<d;i++)
    {
        v[i]+=d1*w[i];
    }

    //final drift
    for(int i=0;i<d;i++)
    {
        x[i]+=c1*v[i];
    }
}
