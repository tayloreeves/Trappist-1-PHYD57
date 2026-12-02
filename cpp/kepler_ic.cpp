#include <cmath>
#include "kepler_ic.hpp"

namespace
{
    const double pi=3.14159265358979323846;

    //number of planets
    constexpr int np=trappist_n-1;

    //trappist-1 data, agol et al. 2021
    const double m_star=0.0898;                 //msun
    const double m_earth=3.0034896e-6;          //msun
    const double epoch=7257.93115525;           //bjd - 2450000
    const double days_per_year=365.25;

    const double P_days[np]={1.510826,2.421937,4.049219,6.101013,9.207540,12.352446,18.772866};
    const double t0[np]    ={7257.55044,7258.58728,7257.06768,7257.82771,7257.07426,7257.71462,7249.60676};
    const double ecosw[np] ={-0.00215,0.00055,-0.00496,0.00433,-0.00840,0.00380,-0.00365};
    const double esinw[np] ={0.00217,0.00001,0.00267,-0.00461,-0.00051,0.00128,-0.00002};
    const double mass_E[np]={1.374,1.308,0.388,0.692,1.039,1.321,0.326};

    //solve kepler's equation M = E - e sin E for E, newton's method
    double solve_E(double M,double e)
    {
        //wrap to [-2pi, 2pi]; start at M for small e, at pi for large e
        M=std::fmod(M,2.0*pi);
        double E=(e<0.8)?M:pi;
        for(int it=0;it<100;it++)
        {
            double dE=(E-e*std::sin(E)-M)/(1.0-e*std::cos(E));
            E-=dE;
            if(std::fabs(dE)<1e-14) break;
        }
        return E;
    }
}

double kepler_mean_motion(double m_star_,double m_planet,double a)
{
    return std::sqrt(gg*(m_star_+m_planet)/(a*a*a));
}

//E gives the position in the orbital plane directly:
//xp = a (cos E - e),  yp = a sqrt(1-e^2) sin E        (r = a (1 - e cos E))
//vp = a Edot (-sin E, sqrt(1-e^2) cos E),  Edot = n / (1 - e cos E)
//then rotate by R = Rz(Omega) Rx(inc) Rz(omega)
int kepler_to_state(double m_star_,double m_planet,double a,double e,
                    double inc,double Omega,double omega,double M0,
                    double out[6])
{
    //also rejects nan
    if(!(a>0.0) || !(e>=0.0) || !(e<1.0) || !(m_star_>=0.0) || !(m_planet>=0.0)
       || !((m_star_+m_planet)>0.0)) return 1;

    double E=solve_E(M0,e);
    double cE=std::cos(E), sE=std::sin(E), s1e2=std::sqrt(1.0-e*e);
    double n=kepler_mean_motion(m_star_,m_planet,a);
    double Edot=n/(1.0-e*cE);

    //orbital plane (x toward periapsis)
    double xp=a*(cE-e),         yp=a*s1e2*sE;
    double vxp=-a*sE*Edot,      vyp=a*s1e2*cE*Edot;

    //rotation to the reference frame, first two columns only (zp = 0)
    double cO=std::cos(Omega), sO=std::sin(Omega);
    double ci=std::cos(inc),   si=std::sin(inc);
    double cw=std::cos(omega), sw=std::sin(omega);
    double R11=cO*cw-sO*sw*ci, R12=-cO*sw-sO*cw*ci;
    double R21=sO*cw+cO*sw*ci, R22=-sO*sw+cO*cw*ci;
    double R31=sw*si,          R32=cw*si;

    out[0]=R11*xp +R12*yp;   out[1]=R21*xp +R22*yp;   out[2]=R31*xp +R32*yp;
    out[3]=R11*vxp+R12*vyp;  out[4]=R21*vxp+R22*vyp;  out[5]=R31*vxp+R32*vyp;
    return 0;
}

double trappist1_a(int k)
{
    double mp=mass_E[k]*m_earth;
    double P=P_days[k]/days_per_year;
    //a^3 = G (M+m) P^2 / (4 pi^2), and G = 4 pi^2, so a^3 = (M+m) P^2
    return std::cbrt((m_star+mp)*P*P);
}

int trappist1_state(double t,double *x,double *v,double *m)
{
    //heliocentric states first, planets in slots 1..7
    double h[trappist_n][6]={{0}};
    m[0]=m_star;

    for(int k=0;k<np;k++)
    {
        double mp=mass_E[k]*m_earth;
        double P=P_days[k]/days_per_year;
        double a=trappist1_a(k);
        double e=std::hypot(ecosw[k],esinw[k]);
        double w=std::atan2(esinw[k],ecosw[k]);
        double n=2.0*pi/P;

        //transit happens when the true longitude is 90 deg: nu = pi/2 - w
        //convert nu -> E -> M at transit, then move to the common epoch
        double nu=0.5*pi-w;
        double E=2.0*std::atan2(std::sqrt(1.0-e)*std::sin(0.5*nu),std::sqrt(1.0+e)*std::cos(0.5*nu));
        double Mtr=E-e*std::sin(E);
        double M0=Mtr+n*((epoch-t0[k])/days_per_year);

        m[k+1]=mp;
        if(kepler_to_state(m_star,mp,a,e,0.0,0.0,w,M0+n*t,h[k+1])) return 1;
    }

    //move to the barycentric frame: star = minus the mass-weighted sum of the planets
    double mt=0.0, cm[6]={0};
    for(int i=0;i<trappist_n;i++)
    {
        mt+=m[i];
        for(int c=0;c<6;c++) cm[c]+=m[i]*h[i][c];
    }
    for(int c=0;c<6;c++) cm[c]/=mt;

    //the star's heliocentric state is zero, so subtracting cm puts everything in the barycentric frame
    for(int i=0;i<trappist_n;i++)
    {
        for(int k=0;k<nd;k++)
        {
            x[nd*i+k]=h[i][k]-cm[k];
            v[nd*i+k]=h[i][3+k]-cm[3+k];
        }
    }
    return 0;
}
