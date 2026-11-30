#include <cstdio>
#include <cmath>
#include <vector>
#include "kepler_ic.hpp"

//tests for kepler_ic: single-orbit identities first, then the trappist-1 setup

static int nfail=0, ntest=0;

static void check(const char *name,double err,double tol)
{
    ntest++;
    bool ok=(err<=tol);
    if(!ok) nfail++;
    std::printf("%-46s err %.2e  tol %.0e  %s\n",name,err,tol,ok?"ok":"FAIL");
}

static double norm3(const double *a)
{
    return std::sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);
}

int main()
{
    const double pi=3.14159265358979323846;
    const double ms=0.0898, mp=4.1e-6;
    const double mu=gg*(ms+mp);
    double s[6];

    //test 1: circular orbit at M0 = 0 starts at (a,0,0) moving along +y at sqrt(mu/a)
    {
        double a=0.03;
        kepler_to_state(ms,mp,a,0.0,0.0,0.0,0.0,0.0,s);
        double vc=std::sqrt(mu/a);
        double err=std::fabs(s[0]-a)+std::fabs(s[1])+std::fabs(s[2])
                  +std::fabs(s[3])+std::fabs(s[4]-vc)+std::fabs(s[5]);
        check("circular orbit start state",err,1e-12);
    }

    //test 2: periapsis at M = 0 (r = a(1-e)), apoapsis at M = pi (r = a(1+e))
    {
        double a=0.05, e=0.3;
        kepler_to_state(ms,mp,a,e,0.0,0.0,0.0,0.0,s);
        double e1=std::fabs(norm3(s)-a*(1.0-e))/a;
        kepler_to_state(ms,mp,a,e,0.0,0.0,0.0,pi,s);
        double e2=std::fabs(norm3(s)-a*(1.0+e))/a;
        check("periapsis distance a(1-e)",e1,1e-12);
        check("apoapsis distance a(1+e)",e2,1e-12);
    }

    //test 3: conic equation r = a(1-e^2)/(1+e cos(theta)), theta = angle from periapsis
    {
        double a=0.05, e=0.6, worst=0.0;
        for(int i=0;i<=360;i++)
        {
            double M=2.0*pi*i/360.0;
            kepler_to_state(ms,mp,a,e,0.0,0.0,0.0,M,s);
            double th=std::atan2(s[1],s[0]);
            double r=a*(1.0-e*e)/(1.0+e*std::cos(th));
            worst=std::fmax(worst,std::fabs(r-norm3(s))/a);
        }
        check("r = a(1-e^2)/(1+e cos theta), e = 0.6",worst,1e-11);
    }

    //test 4: vis-viva, energy and angular momentum for tilted, rotated, eccentric orbits
    {
        double a=0.04, e=0.4, w1=0.0, w2=0.0, w3=0.0;
        double inc=0.7, Om=1.1, om=2.3;
        for(int i=0;i<=360;i++)
        {
            double M=2.0*pi*i/360.0;
            kepler_to_state(ms,mp,a,e,inc,Om,om,M,s);
            double r=norm3(s), v2=s[3]*s[3]+s[4]*s[4]+s[5]*s[5];

            //vis-viva: v^2 = mu (2/r - 1/a)
            w1=std::fmax(w1,std::fabs(v2-mu*(2.0/r-1.0/a))/v2);

            //specific energy = -mu/(2a)
            w2=std::fmax(w2,std::fabs((0.5*v2-mu/r)+mu/(2.0*a))/(mu/(2.0*a)));

            //|r x v| = sqrt(mu a (1-e^2))
            double hx=s[1]*s[5]-s[2]*s[4], hy=s[2]*s[3]-s[0]*s[5], hz=s[0]*s[4]-s[1]*s[3];
            double hm=std::sqrt(hx*hx+hy*hy+hz*hz);
            w3=std::fmax(w3,std::fabs(hm-std::sqrt(mu*a*(1.0-e*e)))/hm);
        }
        check("vis-viva v^2 = mu(2/r - 1/a)",w1,1e-11);
        check("specific energy = -mu/(2a)",w2,1e-11);
        check("angular momentum sqrt(mu a (1-e^2))",w3,1e-11);
    }

    //test 5: inclination 90 deg, Omega = 0, omega = 0: orbit lies in the x-z plane
    {
        kepler_to_state(ms,mp,0.05,0.2,0.5*pi,0.0,0.5*pi,1.0,s);
        //omega = 90 deg and inc = 90 deg puts the periapsis direction along +z, the orbit normal along -y
        double hy=s[2]*s[3]-s[0]*s[5];
        double err=std::fabs(std::fabs(hy)-std::sqrt(mu*0.05*(1.0-0.04)))/std::fabs(hy);
        check("inc = 90 deg: angular momentum along y",err,1e-11);
    }

    //test 6: one full period returns to the start (n*P = 2 pi)
    {
        double a=0.02, e=0.1, M0=0.7;
        double P=2.0*pi/kepler_mean_motion(ms,mp,a);
        double s0[6],s1[6];
        kepler_to_state(ms,mp,a,e,0.3,0.4,0.5,M0,s0);
        kepler_to_state(ms,mp,a,e,0.3,0.4,0.5,M0+kepler_mean_motion(ms,mp,a)*P,s1);
        double err=0.0;
        for(int c=0;c<6;c++) err=std::fmax(err,std::fabs(s0[c]-s1[c]));
        check("state repeats after one period",err,1e-11);
    }

    //test 7: kepler's 3rd law, a^3 = (M+m) P^2 with P in years
    {
        double P=6.101013/365.25, a=trappist1_a(3);
        double err=std::fabs(a*a*a-(ms+0.692*3.0034896e-6)*P*P)/(a*a*a);
        check("planet e: a from kepler's 3rd law",err,1e-12);
    }

    //test 8: bad input is rejected
    {
        double err=0.0;
        err+=(kepler_to_state(ms,mp,-0.01,0.1,0,0,0,0,s)==1)?0:1;   //a < 0
        err+=(kepler_to_state(ms,mp,0.01,1.0,0,0,0,0,s)==1)?0:1;    //e = 1
        err+=(kepler_to_state(ms,mp,0.01,-0.1,0,0,0,0,s)==1)?0:1;   //e < 0
        err+=(kepler_to_state(-1.0,mp,0.01,0.1,0,0,0,0,s)==1)?0:1;  //negative mass
        err+=(kepler_to_state(ms,mp,0.01,0.1,0,0,0,0,s)==0)?0:1;    //valid input accepted
        err+=(kepler_to_state(ms,mp,std::nan(""),0.1,0,0,0,0,s)==1)?0:1;  //nan
        check("invalid input rejected, valid accepted",err,0.0);
    }

    //trappist-1 initial conditions
    {
        int n=trappist_n;
        std::vector<double> x(nd*n),v(nd*n),m(n);
        int bad=trappist1_state(0.0,x.data(),v.data(),m.data());
        check("trappist1_state returns ok",bad,0.0);

        //test 9: barycentre at the origin, total momentum zero
        double mt=0.0, cx[nd]={0}, p[nd]={0};
        for(int i=0;i<n;i++)
        {
            mt+=m[i];
            for(int k=0;k<nd;k++){ cx[k]+=m[i]*x[nd*i+k]; p[k]+=m[i]*v[nd*i+k]; }
        }
        double ec=0.0, ep=0.0;
        for(int k=0;k<nd;k++){ ec=std::fmax(ec,std::fabs(cx[k]/mt)); ep=std::fmax(ep,std::fabs(p[k]/mt)); }
        check("barycentre at origin [au]",ec,1e-15);
        check("total momentum zero [au/yr]",ep,1e-15);

        //test 10: semi-major axes against the table in analysis/trappist_params.py (given to 4 sig figs)
        const double a_tab[7]={0.01154,0.01580,0.02227,0.02925,0.03849,0.04683,0.06189};
        double worst=0.0;
        for(int k=0;k<7;k++) worst=std::fmax(worst,std::fabs(trappist1_a(k)-a_tab[k])/a_tab[k]);
        check("a vs analysis/trappist_params.py (relative)",worst,5e-4);

        //test 11: planet masses and star mass match the table
        const double m_tab[7]={1.374,1.308,0.388,0.692,1.039,1.321,0.326};
        double wm=std::fabs(m[0]-0.0898);
        for(int k=0;k<7;k++) wm=std::fmax(wm,std::fabs(m[k+1]/3.0034896e-6-m_tab[k]));
        check("masses match table",wm,1e-9);

        //test 12: feed the states into fr4_step for one year, energy and angular momentum stay bounded
        auto lz=[&](const std::vector<double>&xx,const std::vector<double>&vv)
        {
            double L=0.0;
            for(int i=0;i<n;i++) L+=m[i]*(xx[nd*i]*vv[nd*i+1]-xx[nd*i+1]*vv[nd*i]);
            return L;
        };
        double E0=energy(n,x.data(),v.data(),m.data()), L0=lz(x,v);
        std::vector<double> w(wsize(n));
        double dt=1.510826/365.25/100.0;           //planet b period / 100
        long ns=std::lround(1.0/dt);
        double dEmax=0.0, dLmax=0.0;
        for(long i=0;i<ns;i++)
        {
            fr4_step(n,x.data(),v.data(),m.data(),dt,w.data());
            if(i%100==0)
            {
                dEmax=std::fmax(dEmax,std::fabs((energy(n,x.data(),v.data(),m.data())-E0)/E0));
                dLmax=std::fmax(dLmax,std::fabs((lz(x,v)-L0)/L0));
            }
        }
        check("fr4 one year: max |dE/E|",dEmax,1e-6);
        check("fr4 one year: max |dLz/Lz|",dLmax,1e-9);
    }

    std::printf("\n%d tests, %d failed\n",ntest,nfail);
    return nfail?1:0;
}
