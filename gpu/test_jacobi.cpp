#include <iostream>
#include <cmath>
#include "jacobi_ic.hpp"

using namespace std;

int main()
{
    const int N = trappist_n;
    const double pi = 3.14159265358979323846;
    double x[N*nd], v[N*nd], m[N];
    double q[N*nd] = {}, u[N*nd] = {};
    bool pass = true;

    // Hand-calculated example with equal masses and q_i = 2.
    // Temporary positions: 0, 2, 3, 11/3, ...; test relative offsets.
    for (int i=0; i<N; ++i) {
        m[i]=1;
        if(i) { q[i*nd]=2; u[i*nd]=4; }
    }
    if(jacobi_to_barycentric(q,u,m,x,v)) return 1;
    double cmx=0, cmv=0, err=0;
    for(int i=1; i<N; ++i) {
        cmx += x[(i-1)*nd]; cmv += v[(i-1)*nd];
        err = fmax(err, fabs(x[i*nd]-cmx/i-2));
        err = fmax(err, fabs(v[i*nd]-cmv/i-4));
    }
    cout << "Synthetic Jacobi recovery error: " << err << endl;
    pass = pass && err < 1e-12;

    // Reconstruct the nominal astronomical state.
    if(nominal_jacobi_state(x,v,m)) return 1;
    JacobiPlanet p[7]; nominal_jacobi_parameters(p);
    double cx[nd]={}, cv[nd]={}, total=0;
    for(int i=0; i<N; ++i) {
        total += m[i];
        for(int k=0; k<nd; ++k) {
            cx[k]+=m[i]*x[i*nd+k]; cv[k]+=m[i]*v[i*nd+k];
        }
    }
    double cmerr=0, momerr=0;
    for(int k=0; k<nd; ++k) {
        cmerr=fmax(cmerr,fabs(cx[k]/total)); momerr=fmax(momerr,fabs(cv[k]));
    }
    cout << "COM position residual (AU): " << cmerr << endl;
    cout << "Total momentum residual: " << momerr << endl;
    pass=pass && cmerr<1e-13 && momerr<1e-13;

    // Independently recover Jacobi periods and eccentricity vectors
    // from barycentric positions and velocities.
    double maxP=0, maxE=0, maxPhase=0;
    double interior=m[0], rx= m[0]*x[0], ry=m[0]*x[1];
    double vx=m[0]*v[0], vy=m[0]*v[1];
    for(int i=1; i<N; ++i) {
        double X=x[i*nd]-rx/interior, Y=x[i*nd+1]-ry/interior;
        double U=v[i*nd]-vx/interior, V=v[i*nd+1]-vy/interior;
        double r=hypot(X,Y), speed2=U*U+V*V, dot=X*U+Y*V;
        double grav=gg*(interior+m[i]);
        double a=1/(2/r-speed2/grav);
        double P=2*pi*sqrt(a*a*a/grav)*365.25;
        double ex=((speed2-grav/r)*X-dot*U)/grav;
        double ey=((speed2-grav/r)*Y-dot*V)/grav;
        maxP=fmax(maxP,fabs(P-p[i-1].period_days));
        maxE=fmax(maxE,fabs(ex-p[i-1].ecosw));
        maxE=fmax(maxE,fabs(ey-p[i-1].esinw));
        // Advance the recovered Kepler phase back to the given t0.
        // This tests internal phase consistency, not observed transit times.
        double e=hypot(ex,ey), w=atan2(ey,ex);
        double E=atan2(dot/(e*sqrt(grav*a)), (1-r/a)/e);
        double M=E-e*sin(E);
        double nu=pi/2-w;
        double Et=2*atan2(sqrt(1-e)*sin(nu/2),sqrt(1+e)*cos(nu/2));
        double expected=Et-e*sin(Et)+2*pi*(7257.93115525-p[i-1].transit_day)/P;
        maxPhase=fmax(maxPhase,fabs(remainder(M-expected,2*pi)));
        rx+=m[i]*x[i*nd]; ry+=m[i]*x[i*nd+1];
        vx+=m[i]*v[i*nd]; vy+=m[i]*v[i*nd+1]; interior+=m[i];
    }
    cout << "Maximum recovered period error (days): " << maxP << endl;
    cout << "Maximum recovered eccentricity component error: " << maxE << endl;
    cout << "Maximum recovered phase error (rad): " << maxPhase << endl;
    pass=pass && maxP<1e-10 && maxE<1e-12 && maxPhase<1e-10;
    cout << "Jacobi tests passed: " << pass << endl;
    return pass?0:1;
}
